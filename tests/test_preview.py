"""Run the public tutorial against a blank, disposable workspace."""

from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from ogs2go import atlas, preview
from ogs2go.evidence import route


class PreviewTests(unittest.TestCase):
    def test_clean_checkout_offline(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            home = root / "runs/web"
            with (
                patch.object(atlas, "ROOT", root),
                patch.object(atlas, "HOME", home),
                patch.object(preview, "HOME", home),
                patch.object(atlas, "ontology", side_effect=AssertionError("needs external data")),
                patch("ogs2go.evidence.online_model", return_value=False),
            ):
                preview.ensure_preview()
                marker = home / "preview/keep"
                marker.touch()
                preview.ensure_preview()
                self.assertTrue(marker.is_file())
                db = atlas.Atlas("preview")
                self.assertEqual((len(db.sp), len(db.groups), len(db.original)), (4, 100, 436))
                for name, source in db.info["sources"].items():
                    self.assertEqual(atlas.sha256(root / source["path"]), source["sha256"], name)
                self.assertTrue(db.info["provenance"]["synthetic"])
                action = route(db, "请计算 N5 分支显著扩张的家族富集")
                self.assertTrue(action["run"])
                result = db.analyze(dict(mode="node", node=action["node"], kind=action["kind"]))
                node = result["tests"][0]
                self.assertEqual((node["n"], node["N"]), (11, 51))
                self.assertEqual((len(node["rows"]), node["significant"]), (9, 2))
                for mode in ("single", "cross"):
                    data = db.analyze(dict(mode=mode, species="Alba", proteins="Alba0001 Alba0002"))
                    self.assertEqual(len(data["tests"]), 1 if mode == "single" else 4)
                    self.assertTrue(data["tests"][0]["rows"])
