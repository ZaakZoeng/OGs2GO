"""Render a clearly labelled exploratory PNG from an existing result table."""
import csv
import json
import sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import textwrap

folder = Path(sys.argv[1])
summary = json.loads((folder/'summary.json').read_text())
with (folder/'go_enrichment_all.tsv').open() as stream:
    rows = list(csv.DictReader(stream, delimiter='\t'))[:20][::-1]
fig, ax = plt.subplots(figsize=(13, 9))
if rows:
    x = [float(r['GeneRatio']) for r in rows]
    q = [float(r['BH_qvalue']) for r in rows]
    hits = [int(r['foreground_hits']) for r in rows]
    points = ax.scatter(x, range(len(rows)), s=[25+18*h for h in hits], c=q,
                        cmap='viridis_r', vmin=0, vmax=1, edgecolors='white')
    ax.set_yticks(range(len(rows)), ['\n'.join(textwrap.wrap(r['GO']+' '+r['Description'], 64)) for r in rows], fontsize=8)
    ax.grid(axis='x', alpha=.2)
    ax.set_axisbelow(True)
    ax.set_xlabel('Fraction of effective target OGs annotated to term')
    fig.colorbar(points, ax=ax, label='BH adjusted P value', pad=.02)
    for h in sorted(set(hits))[::max(1,len(set(hits))//3)]:
        ax.scatter([], [], s=25+18*h, c='#778899', label=f'{h} OGs')
    ax.legend(title='Target hits', loc='upper right', fontsize=8)
else:
    ax.text(.5,.5,'No testable GO terms',ha='center')
ax.set_title('Aurelia coerulea | 100 randomly selected OGs\nExploratory top tested GO terms; significance is not implied', loc='left', fontsize=13, pad=20)
fig.text(.02,.02,f"Effective target: {summary['effective_foreground']}/100 | Background: {summary['effective_background']}/{summary['input_background']} OGs | Tested: {summary['tested_terms']} | BH FDR <= 0.05: {summary['significant_terms']} terms\nRandom seed 20261119; selected without GO information. Engineering example only.",fontsize=9)
fig.tight_layout(rect=(0,.08,1,1))
fig.savefig(folder/'go_exploratory.png', dpi=160)
plt.close(fig)
