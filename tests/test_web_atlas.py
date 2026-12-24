"""Scientific contracts independent of local databases and network availability."""

import json
import tempfile
import unittest
from io import BytesIO, StringIO
from pathlib import Path
from unittest.mock import patch
from wsgiref.util import setup_testing_defaults

import numpy as np
import requests
from Bio import Phylo
from scipy.sparse import csr_matrix

from ogs2go.atlas import Atlas, cafe_nodes
from ogs2go.evidence import route
from ogs2go.jobs import normalize, reference_time_tree
from ogs2go.web import app, compact


class WebTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        db = self.db = Atlas.__new__(Atlas)
        db.sp = ["A", "B"]
        db.info = dict(goVersion="test", names={"A": "Taxon one", "B": "Taxon two"})
        db.original = ["p#1", "copy", "orphan", "unknown", "p#1", "other"]
        db.lookup = [{"p#1": 0, "copy": 1, "orphan": 2, "unknown": 3}, {"p#1": 4, "other": 5}]
        db.group = np.array([0, 0, -1, 1, 0, 2])
        db.groups = ["OG0000001", "OG0000002", "OG0000003"]
        db.ids = {name: i for i, name in enumerate(db.groups)}
        db.species = np.array([0, 0, 0, 0, 1, 1])
        db.codes = ["GO:0000001", "GO:0000002"]
        db.labels = [["function", "MF"], ["process", "BP"]]
        db.mat = csr_matrix([[1, 0], [1, 0], [0, 1], [0, 0], [1, 0], [0, 1]], dtype=np.int32)
        db._og_matrix = None
        db.branches = {}

    def test_single_retains_unassigned_and_unannotated_background(self):
        r = self.db.analyze(
            dict(mode="single", species="A", proteins="p#1 p#1 orphan missing", minimum=1)
        )
        t = r["tests"][0]
        self.assertEqual((t["n"], t["N"], t["available"]), (2, 4, 3))
        self.assertEqual([x[1] for x in r["mapping"]], ["已分组", "未分组", "未找到"])
        self.assertEqual(t["rows"][0][0], "GO:0000002")
        self.assertAlmostEqual(t["rows"][0][-2], 0.5)

    def test_supporting_members_verify_counts_and_disambiguate_species(self):
        r = self.db.analyze(dict(mode="cross", species="A", proteins="p#1", minimum=1))
        self.assertEqual(
            self.db.supporting_members(r, "A", "GO:0000001")["members"], ["p#1", "copy"]
        )
        self.assertEqual(self.db.supporting_members(r, "B", "GO:0000001")["members"], ["p#1"])
        r["tests"][0]["rows"][0][3] += 1
        with self.assertRaises(ValueError):
            self.db.supporting_members(r, "A", "GO:0000001")

    def test_cross_includes_paralogs_and_recalculates_each_background(self):
        r = self.db.analyze(dict(mode="cross", species="A", proteins="p#1 orphan", minimum=1))
        self.assertEqual(r["targets"], {"A": ["p#1", "copy"], "B": ["p#1"]})
        self.assertEqual([(x["n"], x["N"]) for x in r["tests"]], [(2, 4), (1, 2)])
        self.assertAlmostEqual(r["tests"][0]["rows"][0][-1], 1 / 3)
        self.assertEqual(r["tests"][0]["rows"][1][-1], 1)

    def test_node_uses_actual_branch_eligibility_and_counts_each_og_once(self):
        (self.root / "Base_report.cafe").write_text("# IDs of nodes:(B<2>,A<1>)<3>\n")
        (self.root / "tree").write_text("(A:2,B:2);")
        (self.root / "Base_change.tab").write_text(
            "FamilyID\tA<1>\tB<2>\t<3>\nOG0000001\t2\t0\t0\nOG0000002\t-1\t0\t0\nOG0000003\t2\t0\t0\n"
        )
        (self.root / "Base_branch_probabilities.tab").write_text(
            "FamilyID\tA<1>\tB<2>\t<3>\nOG0000002\t0.3\t0.4\tN/A\nOG0000001\t0.01\t0.7\tN/A\n"
        )
        tree, self.db.branches = cafe_nodes(
            self.root / "Base_change.tab",
            self.root / "tree",
            {g: i for i, g in enumerate(self.db.groups)},
        )
        self.assertNotIn(tree["id"], self.db.branches)
        self.assertEqual(tree["children"][1]["sigGain"], 1)
        self.assertEqual(tree["children"][1]["length"], 2)
        for kind, expected in [("gain", (2, 3)), ("sigGain", (1, 2))]:
            r = self.db.analyze(dict(mode="node", node="A<1>", kind=kind, minimum=1))
            t = r["tests"][0]
            self.assertEqual((t["n"], t["N"]), expected)
            self.assertEqual(
                self.db.supporting_members(r, "OG", "GO:0000001")["members"], ["OG0000001"]
            )
            self.assertEqual(next(x[4] for x in t["rows"] if x[0] == "GO:0000001"), 1)
        with self.assertRaises(ValueError):
            self.db.branch("<3>", "gain")

    def test_conflicting_timetree_ages_rejected(self):
        tree = Phylo.read(StringIO("((A:1,B:1):1,C:2);"), "newick")
        with self.assertRaisesRegex(ValueError, "冲突"):
            reference_time_tree(
                tree, dict(A=1, B=2, C=3), lambda a, b: dict(age=10 if b == 2 else 5)
            )

    def test_normalize_audits_unnamed_and_preserves_original_ids(self):
        (self.root / "raw").mkdir()
        (self.root / "raw/A.faa").write_text(">p#1 stuff\nml.p*\n>\nMKQ\n")
        audit = normalize(self.root, [dict(type="upload", code="A")])
        self.assertEqual(audit[0]["generated_ids"], {2: "unnamed_2"})
        self.assertIn("MLXP\n", (self.root / "inputs/proteins.faa").read_text())
        self.assertIn("A__p00000001\tp#1", (self.root / "inputs/protein_ids.tsv").read_text())

    def test_comparison_does_not_mistake_truncation_for_absence(self):
        first = [["GO:0000001", "a", "BP", 3, 4, 1, 0.001, 0.01]]
        second = [["X" + str(i), "b", "BP", 2, 3, 1, 0.1, 0.2] for i in range(350)]
        second.append(["GO:0000001", "a", "BP", 0, 4, 0, 1.0, 1.0])
        data = compact(dict(tests=[dict(rows=r) for r in [first, second]]))
        self.assertIn("GO:0000001", [r[0] for r in data["tests"][1]["comparison"]])

    @patch("ogs2go.evidence.online_model", return_value=False)
    def test_rules_work_offline(self, _):
        self.db.branches = {"A<1>": None}
        result = route(self.db, "节点 1 显著扩张富集")
        self.assertEqual(
            (result["view"], result["node"], result["kind"]), ("node", "A<1>", "sigGain")
        )

    @patch("ogs2go.evidence.online_model", return_value=False)
    def test_graph_node_notation_and_unknown_endpoint(self, _):
        self.db.branches = {"A<1>": None, "<16>": None}
        result = route(self.db, "请计算N16显著收缩富集")
        self.assertEqual(
            (result["view"], result["node"], result["kind"], result["run"]),
            ("node", "<16>", "sigLoss", True),
        )
        self.assertTrue(route(self.db, "A 节点 98 扩张富集")["unknownNode"])
        self.assertFalse(route(self.db, "如何做节点16扩张富集")["run"])
        self.assertEqual(route(self.db, "查看OG0000001的成员")["og"], "OG0000001")

    @patch("ogs2go.evidence.online_model", return_value=True)
    @patch(
        "ogs2go.evidence.completion", return_value='{"view":"single","species":"B","node":"B<2>"}'
    )
    def test_model_cannot_override_named_branch_or_evidence_question(self, *_):
        self.db.branches = {"A<1>": None, "B<2>": None, "<16>": None}
        action = route(self.db, "请计算 N16 分支显著扩张的家族富集")
        self.assertEqual(
            (action["view"], action["node"], action["species"]), ("node", "<16>", None)
        )
        explanation = route(self.db, "请解释 GO:0000002 的富集结果")
        self.assertEqual(
            (explanation["view"], explanation["topic"], explanation["node"]),
            ("evidence", "process", None),
        )

    def test_multi_file_upload_over_one_mib(self):
        # None of the individual files exceed a megabyte.
        fields = {"file" + str(i): ("input.faa", b">x\n" + b"MPA\n" * 80000) for i in range(4)}
        req = requests.Request(
            "POST", "http://localhost/api/submit", files=fields, data={"spec": '{"title":"test"}'}
        ).prepare()
        env = {}
        setup_testing_defaults(env)
        env.update(
            REQUEST_METHOD="POST",
            PATH_INFO="/api/submit",
            HTTP_HOST="localhost",
            CONTENT_LENGTH=str(len(req.body)),
            CONTENT_TYPE=req.headers["Content-Type"],
            HTTP_X_OGS2GO="1",
        )
        env["wsgi.input"] = BytesIO(req.body)

        def accept(spec, parts):
            self.assertEqual(spec["title"], "test")
            for name, (_, payload) in fields.items():
                self.assertEqual(parts[name].file.read(), payload)
            return "submitted"

        with patch("ogs2go.web.jobs.submit", side_effect=accept):
            response = b"".join(app(env, lambda *args: None))
        self.assertEqual(json.loads(response), {"key": "submitted"})


if __name__ == "__main__":
    unittest.main()
