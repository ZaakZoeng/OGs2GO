"""Plot significant GO/KEGG results and assemble the protein-mapping report."""
import csv
import html
import json
import sys
import textwrap
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

root = Path(sys.argv[1])
mapping = json.loads((root/'mapping_summary.json').read_text())
summaries = {}
for mode in ['go','kegg']:
    folder = root/'analysis'/mode
    summary = json.loads((folder/'summary.json').read_text())
    summaries[mode] = summary
    with (folder/(mode+'_enrichment_significant.tsv')).open() as stream:
        rows = list(csv.DictReader(stream,delimiter='\t'))[:20][::-1]
    fig, ax = plt.subplots(figsize=(13,10))
    if rows:
        q = [max(float(r['BH_qvalue']),1e-300) for r in rows]
        points = ax.scatter([float(r['GeneRatio']) for r in rows],range(len(rows)),
            s=[25+6*int(r['foreground_hits']) for r in rows], c=q,cmap='viridis_r',
            norm=LogNorm(vmin=min(q),vmax=max(max(q), min(q)*1.01)),edgecolors='white')
        ax.set_yticks(range(len(rows)),['\n'.join(textwrap.wrap(r.get('GO',r.get('pathway_id'))+' '+r['Description'],62)) for r in rows],fontsize=8)
        fig.colorbar(points,ax=ax,label='BH adjusted P value (log scale)',pad=.02)
        hits=sorted({int(r['foreground_hits']) for r in rows})
        for n in hits[::max(1,len(hits)//3)]: ax.scatter([],[],s=25+6*n,c='#778899',label=f'{n} OGs')
        ax.legend(title='Target hits',loc='best',fontsize=8)
    else: ax.text(.5,.5,'No significant terms',ha='center')
    ax.set_title(f"Aurelia coerulea | {mode.upper()} OG enrichment\nTop 20 significant terms, ranked by BH adjusted P value",loc='left',fontsize=13,pad=18)
    ax.set_xlabel('Target OG fraction')
    ax.grid(axis='x',alpha=.2);ax.set_axisbelow(True)
    fig.text(.02,.02,f"Target: {summary['effective_foreground']} OGs | Background: ALL {summary['effective_background']} Auco OGs (unannotated included)\nTested terms: {summary['tested_terms']} | Significant: {summary['significant_terms']} | Size filter: {summary['min_term_size']}-{summary['max_term_size']} background OGs",fontsize=9)
    fig.tight_layout(rect=(0,.07,1,1))
    fig.savefig(root/(mode+'_significant.png'),dpi=160)
    fig.savefig(root/(mode+'_significant.svg'))
    plt.close(fig)
rows=''.join(f"<tr><td>{mode.upper()}</td><td>{s['annotated_foreground']}/{s['input_foreground']}</td><td>{s['annotated_background']}/{s['input_background']}</td><td>{s['tested_terms']}</td><td>{s['significant_terms']}</td></tr>" for mode,s in summaries.items())
sections=''.join(f'<h2>{mode.upper()}</h2><a href="analysis/{mode}/report.html">完整分析报告及表格</a><p><img src="{mode}_significant.png" alt="{mode} significant terms"></p>' for mode in summaries)
(root/'report.html').write_text('<!doctype html><html lang="zh"><meta charset="utf-8"><title>海月水母指定蛋白 OG 富集</title><style>body{font:16px sans-serif;max-width:1300px;margin:32px auto;line-height:1.7}img{max-width:100%}td,th{padding:8px;border-bottom:1px solid #ddd}</style><h1>海月水母：指定蛋白对应 OG 的 GO／KEGG 富集</h1>'
    f'<p>{int(mapping["unique_input_proteins"]):,} 个独立输入蛋白，其中 {int(mapping["mapping_status"].get("mapped", 0)):,} 个映射到 {int(mapping["target_ogs"]):,} 个 OG。背景为海月水母全部 {int(mapping["background_ogs"]):,} 个 OG，无注释 OG 仍保留在统计分母。每个目标 OG 的功能由该物种全部成员蛋白汇总，同一 OG–条目只计一次。</p>'
    f'<p>存在于蛋白组但未分配 OG 的蛋白有 {int(mapping["mapping_status"].get("present_unassigned", 0)):,} 个。请在逐蛋白映射表中核对。</p>'
    '<p>KEGG 疾病／感染通路名称表示共享的同源功能组件命中，不能据此断言水母患有相应疾病或存在相应感染。GO 条目也来自预测注释。</p>'
    '<p><a href="protein_to_og_audit.tsv">逐蛋白映射</a> · <a href="foreground.tsv">目标 OG</a> · <a href="background.tsv">全部背景 OG</a> · <a href="mapping_summary.json">映射统计与来源</a></p>'
    '<table><tr><th>分析</th><th>有注释目标/全部目标</th><th>有注释背景/全部背景</th><th>检验条目</th><th>显著条目</th></tr>'+rows+'</table>'+sections+'</html>',encoding='utf-8')
