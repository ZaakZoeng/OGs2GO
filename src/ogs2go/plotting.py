"""Result-only scientific plots; never reruns inference or invents calendar ages."""
import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import hashlib
import html
from io import StringIO
import json
import math
from pathlib import Path
import platform
import re
import shutil
import sys
import tempfile
import importlib.metadata
import numpy as np
from Bio import Phylo

ROOT=Path(__file__).resolve().parents[2]
EXP='#CE654C'; CON='#4384AD'; STABLE='#DDE3E8'; INK='#263746'

def digest(path):
    value=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(1024*1024),b''): value.update(block)
    return value.hexdigest()

def dump(path,value):
    Path(path).write_text(json.dumps(value,indent=2,ensure_ascii=False,allow_nan=False)+'\n')

def table(path,header,rows):
    with Path(path).open('w',newline='') as stream:
        writer=csv.writer(stream,delimiter='\t',lineterminator='\n')
        writer.writerow(header); writer.writerows(rows)

def read_tsv(path):
    with Path(path).open() as stream:
        reader=csv.DictReader(stream,delimiter='\t'); return reader.fieldnames,list(reader)

def load_counts(path,species):
    header,rows=read_tsv(path)
    if set(header)!=set(['Orthogroup','Total']+species): raise ValueError('Unexpected count matrix species')
    ids=[r['Orthogroup'] for r in rows]
    counts=np.array([[int(r[s]) for s in species] for r in rows],dtype=np.int64)
    if len(set(ids))!=len(ids) or np.any(counts<0) or np.any(counts.sum(axis=1)==0): raise ValueError('Invalid/duplicate orthogroup counts')
    if not np.array_equal(counts.sum(axis=1),np.array([int(r['Total']) for r in rows])): raise ValueError('Orthogroup Total mismatch')
    return ids,counts

def intersections(counts):
    return Counter(tuple(int(x) for x in row) for row in (counts>0))

def classify(counts):
    occupancy=(counts>0).sum(axis=1)
    universal=occupancy==counts.shape[1]
    strict=np.all(counts==1,axis=1)
    partial_single=(~universal)&(occupancy>1)&np.all(counts<=1,axis=1)
    return occupancy,{'Universal single-copy':strict,'Universal with duplication':universal&~strict,'Partial single-copy':partial_single,'Partial with duplication':(~universal)&(occupancy>1)&~partial_single,'Single-species OG':occupancy==1}

def parse_annotations(path,species,totals):
    features=['Annotation','GO','COG','KEGG_ko','EC','PFAMs']
    coverage={s:Counter() for s in species}; cog={s:Counter() for s in species}; go=Counter(); ko=Counter()
    seen=set(); pair_count=0; header=None
    with Path(path).open() as stream:
        for line in stream:
            if line.startswith('#query\t'): header=line.lstrip('#').rstrip('\n').split('\t'); continue
            if not line.strip() or line.startswith('#'): continue
            if header is None: raise ValueError('Missing eggNOG header')
            cells=line.rstrip('\n').split('\t')
            if len(cells)!=len(header): raise ValueError('Malformed eggNOG row')
            row=dict(zip(header,cells)); query=row['query']; s=query.split('__',1)[0]
            if s not in coverage or query in seen: raise ValueError('Unexpected species/duplicate query')
            seen.add(query); coverage[s]['Annotation']+=1
            gos={x for x in row['GOs'].split(',') if x.startswith('GO:')}
            kos={x for x in row['KEGG_ko'].split(',') if x not in {'','-'}}
            go.update(gos); ko.update(kos); pair_count+=len(gos)
            vals={'GO':bool(gos),'COG':row['COG_category'] not in {'','-'},'KEGG_ko':bool(kos),'EC':row['EC'] not in {'','-'},'PFAMs':row['PFAMs'] not in {'','-'}}
            coverage[s].update([k for k,v in vals.items() if v])
            if vals['COG']: cog[s].update(set(row['COG_category']))
    if any(coverage[s]['Annotation']>totals[s] for s in species): raise ValueError('Annotation count exceeds input')
    return coverage,cog,go,ko,pair_count

def cafe_tree(cafe_report,source_tree,columns):
    with Path(cafe_report).open() as stream:
        text=next(line.split(':',1)[1].strip() for line in stream if line.startswith('# IDs of nodes:'))
    tree=Phylo.read(StringIO(text+';'),'newick')
    expected=Phylo.read(source_tree,'newick')
    clean=lambda n:re.sub(r'<\d+>','',n or '')
    lengths={frozenset(t.name for t in n.get_terminals()):n.branch_length for n in expected.find_clades()}
    for n in tree.find_clades():
        taxa=frozenset(clean(t.name) for t in n.get_terminals())
        if taxa not in lengths: raise ValueError('CAFE node topology differs from supplied synthetic tree')
        n.branch_length=lengths[taxa]
        if n is not tree.root and n.name not in columns: raise ValueError('Unmapped CAFE node: '+str(n.name))
    return tree

def ordered_tree(tree,order):
    rank={s:i for i,s in enumerate(order)}
    clean=lambda name:re.sub(r'<\d+>','',name or '')
    def sort(n):
        n.clades.sort(key=lambda c:min(rank[clean(t.name)] for t in c.get_terminals()))
        for c in n.clades: sort(c)
    sort(tree.root); return tree

def coords(tree):
    x={tree.root:0.0}; y={t:float(i) for i,t in enumerate(tree.get_terminals())}
    def visit(n):
        for c in n.clades: x[c]=x[n]+float(c.branch_length or 0); visit(c)
        if n.clades:y[n]=sum(y[c] for c in n.clades)/len(n.clades)
    visit(tree.root);return x,y

def configure():
    global plt,Patch,Wedge,AnnotationBbox,DrawingArea
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch,Wedge
    from matplotlib.offsetbox import AnnotationBbox,DrawingArea
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.titlesize':14,'axes.labelsize':11,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':INK,'text.color':INK,'xtick.color':INK,'ytick.color':INK,'axes.edgecolor':'#B6C1CB','figure.facecolor':'white','savefig.facecolor':'white','svg.fonttype':'none','pdf.fonttype':42,'axes.unicode_minus':False})

class Gallery:
    def __init__(self,path,config):
        from matplotlib.backends.backend_pdf import PdfPages
        self.path=path;self.config=config;self.items=[];self.pdf=PdfPages(path/'all_figures.pdf')
    def save(self,fig,name,title,caption,test=False):
        fig.suptitle(title,x=0.055,y=0.975,ha='left',fontweight='bold',fontsize=18,color=INK)
        footer='ENGINEERING DEMO | synthetic time units, NOT Ma | no calibrated evolutionary conclusion' if test else 'BasalMetazoans | 9 species | protein-level counts; isoforms have not been collapsed'
        fig.text(.055,.015,footer,fontsize=9,color='#A34639' if test else '#60707F')
        fig.subplots_adjust(top=.87,bottom=.14,left=.09,right=.95)
        for fmt in self.config['formats']:
            fig.savefig(self.path/(name+'.'+fmt),dpi=self.config['dpi'])
        self.pdf.savefig(fig)
        self.items.append(dict(id=name,title=title,caption=caption,synthetic=test))
        plt.close(fig)
        print('Saved '+name,flush=True)
    def close(self,summary):
        self.pdf.close()
        cards=[]
        for item in self.items:
            name=item['id'];esc=html.escape
            cards.append('<section><h2>'+esc(item['title'])+'</h2><p>'+esc(item['caption'])+'</p><a href="'+name+'.png"><img loading="lazy" src="'+name+'.png"></a><p>'+ ' · '.join('<a href="'+name+'.'+ext+'">'+ext.upper()+'</a>' for ext in self.config['formats'])+'</p></section>')
        head='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>BasalMetazoans 结果图谱</title><style>body{font:16px/1.65 system-ui,sans-serif;background:#f2f5f8;color:#243746;max-width:1400px;margin:32px auto;padding:0 24px}section,header{background:white;padding:24px 30px;border-radius:14px;margin-bottom:24px}img{width:100%;height:auto}a{color:#207b80}.notice{border-left:5px solid #ce654c;padding-left:16px}h1,h2{line-height:1.25}pre{white-space:pre-wrap}</style><header><h1>BasalMetazoans · 三工具结果可视化</h1><p>9 个物种 · 204,267 条输入蛋白 · '+str(len(self.items))+' 幅图</p><p class="notice">OrthoFinder 物种树的枝长表示序列替换尺度。带时间轴的 CAFE 图使用原验收运行的人工树；单位不是 Ma，不能作为真实分歧时间或正式扩张收缩结论。两棵树的拓扑并不完全一致，分别展示，不混合节点。</p><p>九物种交集采用精确 UpSet；Venn 为明确标注的三集合视图。所有计数表在 tables/。GO 与 KO 图为注释频数，不是富集检验；未进行 GO 祖先传播。</p><p><a href="all_figures.pdf">完整图册 PDF</a> · <a href="summary.json">统计摘要</a> · <a href="manifest.json">来源与复现记录</a></p></header>'
        (self.path/'index.html').write_text(head+''.join(cards)+'</html>')
        dump(self.path/'summary.json',summary)
        from PIL import Image,ImageOps,ImageDraw
        thumbs=[]
        for item in self.items:
            with Image.open(self.path/(item['id']+'.png')) as im:
                thumb=ImageOps.contain(im.convert('RGB'),(650,420))
                tile=Image.new('RGB',(680,455),'white');tile.paste(thumb,((680-thumb.width)//2,25));ImageDraw.Draw(tile).text((15,6),item['id'],fill='#263746');thumbs.append(tile)
        sheet=Image.new('RGB',(680*3,455*math.ceil(len(thumbs)/3)),'#e8edf2')
        for i,tile in enumerate(thumbs):sheet.paste(tile,((i%3)*680,(i//3)*455))
        sheet.save(self.path/'contact_sheet.jpg',quality=90)


def tree_plot(ax,tree,config,synthetic=False):
    x,y=coords(tree);tips=tree.get_terminals();maxx=max(x[t] for t in tips)
    for n in tree.get_nonterminals():
        ax.plot([x[n],x[n]],[min(y[c] for c in n.clades),max(y[c] for c in n.clades)],color='#798895',lw=1.5,zorder=1)
        for c in n.clades:ax.plot([x[n],x[c]],[y[c],y[c]],color='#798895',lw=1.5,zorder=1)
    for t in tips:
        s=re.sub(r'<\d+>','',t.name);color=config['colors'][config['groups'][s]]
        ax.plot(x[t],y[t],'o',ms=5,color=color,zorder=4)
        ax.text(x[t]+maxx*.025,y[t],s+'  '+config['scientific_names'][s],va='center',fontsize=11,color=color)
    ax.set_xlim(-maxx*.03,maxx*1.65);ax.set_ylim(len(tips)-.5,-.7);ax.set_yticks([])
    for edge in ['left','top','right']:ax.spines[edge].set_visible(False)
    if synthetic:
        ax.set_xticks(np.arange(0,round(maxx)+1));ax.set_xticklabels([str(round(maxx)-i) for i in np.arange(0,round(maxx)+1)])
        ax.set_xlabel('Synthetic age before present (arbitrary units; NOT Ma)',loc='left')
    else:
        ax.set_xticks(np.linspace(0,maxx,6));ax.xaxis.set_major_formatter('{x:.2f}');ax.set_xlabel('Distance from root (substitutions per site)',loc='left')
    ax.spines['bottom'].set_bounds(0,maxx)
    return x,y,maxx


def build(config,work,source):
    r=json.loads((source/'report.json').read_text())
    if r.get('status')!='passed':raise ValueError('Source run has not passed')
    a=r['replicates'][0]['artifacts'];order=config['species_order'];n=len(order)
    paths={k:Path(v) for group in a.values() for k,v in group.items()}
    ofroot=paths['orthogroups'].parent.parent
    audit=json.loads((source/'inputs/audit.json').read_text());totals={x['species']:x['selected_proteins'] for x in audit}
    ids,counts=load_counts(Path(a['orthology']['counts']),order)
    occ,classes=classify(counts);present=counts>0;sets={s:{g for g,v in zip(ids,present[:,i]) if v} for i,s in enumerate(order)}
    if len(ids)!=r['replicates'][0]['metrics']['orthogroups']:raise ValueError('Orthogroup metric mismatch')
    single_file=ofroot/'Orthogroups/Orthogroups_SingleCopyOrthologues.txt'
    official_single={s for s in single_file.read_text().splitlines() if s}
    computed_single={g for g,flag in zip(ids,classes['Universal single-copy']) if flag}
    if official_single!=computed_single:raise ValueError('Strict single-copy list disagrees with matrix')
    inter=intersections(counts)
    if sum(inter.values())!=len(ids):raise ValueError('Intersection conservation failed')
    assigned=counts.sum(axis=0);unassigned=np.array([totals[s] for s in order])-assigned
    if np.any(unassigned<0):raise ValueError('Assigned protein count exceeds input')
    tabs=work/'tables';tabs.mkdir()
    table(tabs/'species_summary.tsv',['species','input_proteins','assigned_proteins','unassigned_proteins','present_orthogroups','single_species_orthogroups'],[[s,totals[s],int(assigned[i]),int(unassigned[i]),len(sets[s]),int(np.sum((occ==1)&present[:,i]))] for i,s in enumerate(order)])
    table(tabs/'orthogroup_classification.tsv',['Orthogroup','present_species','total_proteins','category',*order],[[g,int(occ[i]),int(counts[i].sum()),next(k for k,v in classes.items() if v[i]),*map(int,counts[i])] for i,g in enumerate(ids)])
    table(tabs/'intersections_all.tsv',['pattern','orthogroups','species',*order],[[ ''.join(map(str,p)),v,','.join(s for s,b in zip(order,p) if b),*p] for p,v in sorted(inter.items(),key=lambda q:(-q[1],q[0]))])
    table(tabs/'strict_single_copy_orthogroups.tsv',['Orthogroup'],[[g] for g in sorted(computed_single)])
    gallery=Gallery(work,config)
    # 01 protein assignment
    fig,ax=plt.subplots(figsize=(13,6.5));shared=counts[occ>1].sum(axis=0);restricted=counts[occ==1].sum(axis=0);bottom=np.zeros(n)
    for label,val,color in [('Shared orthogroups',shared,'#328F88'),('Single-species orthogroups',restricted,'#D19B4B'),('Unassigned proteins',unassigned,'#CAD3DB')]:
        ax.bar(order,val,bottom=bottom,label=label,color=color,width=.65);bottom+=val
    for i,s in enumerate(order):ax.text(i,totals[s]+800,f'{totals[s]:,}',ha='center',fontsize=10)
    ax.set_ylim(0,max(totals.values())*1.18);ax.set_ylabel('Number of proteins');ax.legend(frameon=False,ncol=3,loc='upper right');ax.yaxis.set_major_formatter('{x:,.0f}')
    gallery.save(fig,'01_protein_assignment','Protein assignment to orthogroups','共享同源组、仅单物种出现的同源组和未分组蛋白。单物种出现不等于物种特异起源；当前计数单位为蛋白。')
    # 02 occupancy and OG size
    fig,axs=plt.subplots(1,2,figsize=(13,6));vals=np.bincount(occ,minlength=n+1)[1:];axs[0].bar(range(1,n+1),vals,color=['#D19B4B']+['#7EAFAB']*(n-2)+['#228C83'])
    for i,v in enumerate(vals,1):axs[0].text(i,v+max(vals)*.015,f'{v:,}',ha='center',fontsize=9)
    axs[0].set(xlabel='Species present per orthogroup',ylabel='Number of orthogroups',xticks=range(1,n+1));axs[0].set_ylim(0,max(vals)*1.18)
    axs[1].hist(counts.sum(axis=1),bins=np.geomspace(1,counts.sum(axis=1).max()+1,28),color='#517FA4',edgecolor='white');axs[1].set_xscale('log');axs[1].set(xlabel='Proteins per orthogroup (log scale)',ylabel='Number of orthogroups')
    gallery.save(fig,'02_orthogroup_distribution','Orthogroup occupancy and size','左图按出现物种数统计同源组；右图为同源组蛋白总数分布。全部 19,235 个同源组均包含在内。')
    # 03 copy classes
    palette=['#1C6C65','#6EABA5','#6B93BA','#AAC2D8','#D5A35C'];fig,ax=plt.subplots(figsize=(13,6.5));bottom=np.zeros(n)
    for (label,mask),color in zip(classes.items(),palette):
        v=present[mask].sum(axis=0);ax.bar(order,v,bottom=bottom,label=label,color=color,width=.65);bottom+=v
    ax.set_ylabel('Orthogroups present in each species');ax.legend(frameon=False,fontsize=9,ncol=2,loc='upper right');ax.set_ylim(0,max(bottom)*1.28)
    gallery.save(fig,'03_single_copy','Single-copy and multi-copy orthogroups','严格全物种单拷贝要求每个物种恰好一条蛋白（142 组）；partial single-copy 要求只在部分物种出现，且出现的物种均只有一条。此图统计同源组，不是蛋白条数。')
    shared_matrix=present.astype(np.int64).T@present.astype(np.int64);size=np.diag(shared_matrix);jaccard=shared_matrix/(size[:,None]+size[None,:]-shared_matrix)
    table(tabs/'pairwise_shared_orthogroups.tsv',['species',*order],[[s,*map(int,shared_matrix[i])] for i,s in enumerate(order)])
    table(tabs/'pairwise_jaccard.tsv',['species',*order],[[s,*map(float,jaccard[i])] for i,s in enumerate(order)])
    for matrix,name,title,fmt,cmap in [(shared_matrix,'04_overlap_heatmap','Pairwise orthogroup overlap',',.0f','YlGnBu'),(jaccard,'05_jaccard_heatmap','Pairwise Jaccard similarity','.2f','GnBu')]:
        fig,ax=plt.subplots(figsize=(10,8));image=ax.imshow(matrix,cmap=cmap);ax.set_xticks(range(n),order,rotation=45,ha='right');ax.set_yticks(range(n),order)
        for i in range(n):
            for j in range(n):ax.text(j,i,format(matrix[i,j],fmt),ha='center',va='center',fontsize=9,color='white' if matrix[i,j]>matrix.max()*.65 else INK)
        fig.colorbar(image,ax=ax,shrink=.8,label='Shared orthogroups' if 'overlap' in name else 'Intersection / union')
        gallery.save(fig,name,title,'两物种同源组集合的交集计数，或交集/并集的 Jaccard 系数；基于完整物种集合，未抽样。')
    # 06 exact UpSet
    top=sorted(inter.items(),key=lambda q:(-q[1],q[0]))[:config['upset_top']];fig=plt.figure(figsize=(17,9));gs=fig.add_gridspec(2,2,width_ratios=[1.7,8],height_ratios=[2.4,2],hspace=.08,wspace=.05);ax=fig.add_subplot(gs[0,1]);dots=fig.add_subplot(gs[1,1]);left=fig.add_subplot(gs[1,0],sharey=dots)
    values=[v for _,v in top];ax.bar(range(len(top)),values,color='#228C83');ax.set_ylabel('Exact intersection size');ax.set_xticks([]);ax.set_ylim(0,max(values)*1.18)
    for i,v in enumerate(values):ax.text(i,v+max(values)*.015,str(v),ha='center',fontsize=8,rotation=45)
    for j,(pattern,v) in enumerate(top):
        yes=[i for i,b in enumerate(pattern) if b];dots.scatter([j]*n,range(n),color='#DEE4E9',s=22);dots.plot([j,j],[min(yes),max(yes)],color=INK,lw=1.7);dots.scatter([j]*len(yes),yes,color=INK,s=30,zorder=3)
    dots.set(ylim=(n-.5,-.5),xlim=(-.6,len(top)-.4));ax.set_xlim(-.6,len(top)-.4);dots.set_xticks([]);dots.set_yticks([]);left.barh(range(n),[len(sets[s]) for s in order],color=[config['colors'][config['groups'][s]] for s in order]);left.set_yticks(range(n),order);left.invert_xaxis();left.set_xlabel('Set size');left.tick_params(axis='x',labelsize=8);dots.tick_params(axis='y',labelleft=False,left=False)
    for axx in [dots,left]:
        for edge in ['top','right','bottom']:axx.spines[edge].set_visible(False)
    coverage_top=sum(values)/len(ids);fig.text(.35,.09,f'Top {len(top)} of {len(inter)} non-empty exact intersections; {coverage_top:.1%} of all orthogroups shown',fontsize=11)
    gallery.save(fig,'06_upset','Nine-species exact intersection (UpSet)','柱子表示精确交集：仅在黑点对应物种出现，在其余物种缺失。展示数量最多的 25 个模式；完整模式及计数见 intersections_all.tsv。')
    # 07 focused Venn views
    from matplotlib_venn import venn3
    fig,axs=plt.subplots(1,3,figsize=(17,6.5));panels=[([sets['Auco'],sets['Neve'],sets['Clhe']],['Auco','Neve','Clhe'],'Cnidaria species'),([sets['TrH1']|sets['TrH2'],sets['HoH13'],sets['ClH23']],['Trichoplax\n(H1 + H2)','Hoilungia','Cladtertia'],'Placozoa genera'),([set.union(*(sets[s] for s in order if config['groups'][s]=='Placozoa')),set.union(*(sets[s] for s in order if config['groups'][s]=='Cnidaria')),sets['Dare']],['Placozoa','Cnidaria','Bilateria\n(Dare)'],'Three group unions; Porifera omitted')]
    venn_rows=[]
    for ax,(collections,labels,title) in zip(axs,panels):
        venn3(collections,set_labels=labels,ax=ax,set_colors=['#228C83','#D19B4B','#668DB0'],alpha=.48);ax.set_title(title,fontsize=12,pad=20)
        universe=set.union(*collections)
        for bits in [(1,0,0),(0,1,0),(1,1,0),(0,0,1),(1,0,1),(0,1,1),(1,1,1)]:venn_rows.append([title,''.join(map(str,bits)),sum(tuple(int(g in s) for s in collections)==bits for g in universe)])
    table(tabs/'venn_exact_regions.tsv',['panel','pattern','orthogroups'],venn_rows)
    gallery.save(fig,'07_venn','Focused three-set Venn diagrams','三个限定集合视图：刺胞动物的三个物种；扁盘动物的三个属（Trichoplax 合并 H1/H2）；Placozoa、Cnidaria、Bilateria 的同源组并集。右图明确不包含 Porifera。圆形面积和交叠面积为近似布局，数值为精确集合计数；九物种总体交集以 UpSet 为准。')
    # 08 inferred species phylogram
    inferred=ordered_tree(Phylo.read(a['orthology']['species_tree'],'newick'),order);fig,ax=plt.subplots(figsize=(15,8));x,y,m=tree_plot(ax,inferred,config)
    for node in inferred.get_nonterminals():
        if node is not inferred.root and node.confidence is not None:ax.annotate(f'{node.confidence:g}',(x[node],y[node]),xytext=(-3,7),textcoords='offset points',ha='right',fontsize=8,color='#667987')
    gallery.save(fig,'08_species_phylogram','OrthoFinder species tree | sequence scale','OrthoFinder 实际输出的有根物种树。枝长表示 substitutions/site，不是时间。内部数字按原文件复现，不解释为真实年龄。')
    # CAFE node mapping and reconstruction
    cafe_dir=Path(a['cafe']['changes']).parent;header,change_rows=read_tsv(a['cafe']['changes']);columns=header[1:];cafe_matrix=np.array([[int(r[c]) for c in columns] for r in change_rows]);cafe_ids=[r['FamilyID'] for r in change_rows]
    _,retained=read_tsv(a['cafe']['counts']);retained_ids={q['Family ID'] for q in retained}
    if set(cafe_ids)!=retained_ids or len(cafe_ids)!=len(retained_ids):raise ValueError('CAFE family IDs mismatch')
    _,p_rows=read_tsv(a['cafe']['family_results'])
    if {q['#FamilyID'] for q in p_rows}!=retained_ids or any(not 0<=float(q['pvalue'])<=1 for q in p_rows):raise ValueError('CAFE p-value table mismatch')
    synthetic_path=source/'inputs/CAFE_SYNTHETIC_TEST_ONLY.nwk';tree=ordered_tree(cafe_tree(cafe_dir/'Base_report.cafe',synthetic_path,columns),order)
    x,y,m=coords(tree)[0],coords(tree)[1],None
    depths=[tree.distance(t) for t in tree.get_terminals()]
    if max(depths)-min(depths)>1e-8:raise ValueError('Synthetic tree is not ultrametric')
    height=depths[0];branch={c:dict(expanded=int(np.sum(cafe_matrix[:,i]>0)),contracted=int(np.sum(cafe_matrix[:,i]<0)),unchanged=int(np.sum(cafe_matrix[:,i]==0)),net_copy_change=int(cafe_matrix[:,i].sum())) for i,c in enumerate(columns)}
    _,clades=read_tsv(cafe_dir/'Base_clade_results.txt')
    for q in clades:
        b=branch[q['#Taxon_ID']]
        if b['expanded']!=int(q['Increase']) or b['contracted']!=int(q['Decrease']):raise ValueError('CAFE summary disagrees with changes')
    parent={c:n for n in tree.find_clades() for c in n.clades};branches=[node for node in tree.find_clades() if node is not tree.root]
    table(tabs/'cafe_branch_summary.tsv',['node','descendant_species','parent_age_artificial','child_age_artificial','expanded','contracted','unchanged','net_copy_change'],[[node.name,','.join(re.sub(r'<\d+>','',t.name) for t in node.get_terminals()),height-x[parent[node]],height-x[node],*[branch[node.name][k] for k in ['expanded','contracted','unchanged','net_copy_change']]] for node in branches])
    table(tabs/'cafe_node_mapping.tsv',['node','descendant_species','is_tip'],[[node.name,','.join(re.sub(r'<\d+>','',t.name) for t in node.get_terminals()),int(node.is_terminal())] for node in tree.find_clades()])
    # 09 synthetic age tree
    fig,ax=plt.subplots(figsize=(15,8));tx,ty,maximum=tree_plot(ax,tree,config,True)
    for node in tree.get_nonterminals():ax.annotate(node.name,(tx[node],ty[node]),xytext=(-5,8),textcoords='offset points',ha='right',fontsize=10,color='#A34639')
    gallery.save(fig,'09_synthetic_time_tree','CAFE input tree | SYNTHETIC TIME ONLY','直接展示原 CAFE 运行所用人工超度量树及节点编号。时间轴为 artificial_units，绝不是 Ma。该树与 OrthoFinder 推断树的刺胞动物内部关系不同，不进行节点编号混用。',True)
    # 10 terminal branch bars
    terminal={re.sub(r'<\d+>','',node.name):branch[node.name] for node in tree.get_terminals()};fig,ax=plt.subplots(figsize=(13,7));pos=np.arange(n)
    ax.barh(pos-.17,[terminal[s]['expanded'] for s in order],height=.3,label='Expanded families',color=EXP);ax.barh(pos+.17,[-terminal[s]['contracted'] for s in order],height=.3,label='Contracted families',color=CON);ax.axvline(0,color=INK,lw=.8);ax.set_yticks(pos,order);ax.invert_yaxis();ax.set_xlabel('Number of families (contractions shown to the left)');ax.legend(frameon=False,loc='lower right');ax.set_xlim(-max(v['contracted'] for v in terminal.values())*1.2,max(v['expanded'] for v in terminal.values())*1.2)
    for i,s in enumerate(order):ax.text(terminal[s]['expanded']+30,i-.17,str(terminal[s]['expanded']),va='center',fontsize=9);ax.text(-terminal[s]['contracted']-30,i+.17,str(terminal[s]['contracted']),ha='right',va='center',fontsize=9)
    gallery.save(fig,'10_expansion_contraction','Terminal-branch expansion and contraction | TEST ONLY','每个末端分支上重建为增加或减少的家族数量，使用全部 7,054 个建模家族，未作显著性过滤。家族总体 p 值不等于分支特异显著性。',True)
    # 11 pies on synthetic tree
    fig,ax=plt.subplots(figsize=(17,10));tx,ty,maximum=tree_plot(ax,tree,config,True)
    for node in branches:
        b=branch[node.name];values=[b['expanded'],b['contracted'],b['unchanged']];area=DrawingArea(26,26,0,0);start=90
        for value,color in zip(values,[EXP,CON,STABLE]):
            end=start+360*value/len(cafe_ids);area.add_artist(Wedge((13,13),12,start,end,facecolor=color,edgecolor='white',linewidth=.4));start=end
        ax.add_artist(AnnotationBbox(area,(tx[node],ty[node]),frameon=False,pad=0,zorder=5))
        ax.annotate(f"{node.name}\n+{b['expanded']} / -{b['contracted']}",(tx[node],ty[node]),xytext=(0,-27),textcoords='offset points',ha='center',fontsize=7.5,color=INK)
    ax.legend(handles=[Patch(facecolor=EXP,label='Expanded'),Patch(facecolor=CON,label='Contracted'),Patch(facecolor=STABLE,label='Unchanged')],frameon=False,ncol=3,loc='upper right')
    gallery.save(fig,'11_cafe_pie_tree','Family turnover on the synthetic time tree | TEST ONLY','每个非根节点饼图对应其入分支；红色为增加、蓝色为减少、灰色为不变。分母均为 7,054 个建模家族，根节点没有入分支，不绘制根饼图。旁边为 CAFE 节点号和增加/减少家族数。',True)
    # 12 branch interval timeline
    fig,ax=plt.subplots(figsize=(14,10));ordered=sorted(branches,key=lambda node:(not node.is_terminal(),min(order.index(re.sub(r'<\d+>','',t.name)) for t in node.get_terminals()),node.name));max_events=max(max(b['expanded'],b['contracted']) for b in branch.values())
    for i,node in enumerate(ordered):
        b=branch[node.name];start=height-tx[parent[node]];end=height-tx[node]
        ax.plot([start,end],[i,i],color=STABLE,lw=1)
        for offset,key,color in [(-.13,'expanded',EXP),(.13,'contracted',CON)]:
            if b[key]:ax.plot([start,end],[i+offset,i+offset],color=color,lw=1+9*b[key]/max_events,solid_capstyle='butt')
        ax.text(-.12,i,f"+{b['expanded']} / -{b['contracted']}",va='center',fontsize=9)
    ax.set_yticks(range(len(ordered)),[node.name for node in ordered]);ax.set_ylim(len(ordered)-.3,-.6);ax.set_xlim(height+.2,-1.1);ax.set_xticks(range(int(height)+1));ax.set_xlabel('Synthetic age (arbitrary units; NOT Ma)');ax.grid(axis='x',color='#E8EDF1');ax.set_axisbelow(True)
    gallery.save(fig,'12_branch_timeline','Branch intervals and reconstructed turnover | TEST ONLY','横线覆盖分支的人工时间区间，线宽表示增加或减少家族数。不能确定变化发生于分支内的具体时间，不把事件放到伪造的真实年代。',True)
    # Annotation streaming summaries
    coverage,cog,go,ko,pairs=parse_annotations(a['annotation']['annotations'],order,totals)
    if sum(v['Annotation'] for v in coverage.values())!=r['replicates'][0]['metrics']['annotation_rows']:raise ValueError('Annotation row total mismatch')
    annotation_receipt=json.loads((source/'replicate-1/annotation.json').read_text())
    if pairs!=annotation_receipt['metrics']['gene_go_pairs']:raise ValueError('GO pair count differs from validated output')
    table(tabs/'annotation_coverage.tsv',['species','input_proteins','annotated','with_GO','with_COG','with_KEGG_KO','with_EC','with_PFAM'],[[s,totals[s],*[coverage[s][k] for k in ['Annotation','GO','COG','KEGG_ko','EC','PFAMs']]] for s in order])
    # 13 annotation coverage
    fig,ax=plt.subplots(figsize=(13,7));bottom=np.zeros(n)
    for label,v,color in [('Annotated with GO',[coverage[s]['GO'] for s in order],'#228C83'),('Annotated without GO',[coverage[s]['Annotation']-coverage[s]['GO'] for s in order],'#9BC6C1'),('No annotation',[totals[s]-coverage[s]['Annotation'] for s in order],STABLE)]:
        vals=100*np.array(v)/np.array([totals[s] for s in order]);ax.bar(order,vals,bottom=bottom,label=label,color=color,width=.65);bottom+=vals
    ax.set(ylim=(0,115),ylabel='Percentage of all input proteins');ax.legend(frameon=False,ncol=3,loc='upper right')
    for i,s in enumerate(order):ax.text(i,102,f"{coverage[s]['Annotation']/totals[s]:.1%}",ha='center',fontsize=9)
    gallery.save(fig,'13_annotation_coverage','eggNOG annotation coverage by species','分母为各物种全部输入蛋白。区分带 GO 注释、已注释但无 GO，以及未获得注释的蛋白；顶部数字为获得任意 eggNOG 注释的比例。')
    # 14 feature coverage
    features=['Annotation','GO','COG','KEGG_ko','EC','PFAMs'];feature_matrix=np.array([[100*coverage[s][f]/totals[s] for f in features] for s in order]);fig,ax=plt.subplots(figsize=(11,8));im=ax.imshow(feature_matrix,cmap='YlGnBu',vmin=0,vmax=100,aspect='auto');ax.set_xticks(range(len(features)),['Any annotation','GO','COG','KEGG KO','EC','Pfam'],rotation=25,ha='right');ax.set_yticks(range(n),order)
    for i in range(n):
        for j in range(len(features)):ax.text(j,i,f'{feature_matrix[i,j]:.1f}%',ha='center',va='center',fontsize=10,color='white' if feature_matrix[i,j]>65 else INK)
    fig.colorbar(im,ax=ax,shrink=.8,label='% of all input proteins')
    gallery.save(fig,'14_annotation_features','Coverage of functional annotation fields','每列为该字段至少有一个有效注释的蛋白比例；不同字段重叠，列间不能相加。全部以输入蛋白数为分母。')
    # 15 COG categories
    codes=sorted(set.union(*(set(v) for v in cog.values())));cog_matrix=np.array([[100*cog[s][c]/max(1,coverage[s]['COG']) for c in codes] for s in order]);table(tabs/'cog_categories.tsv',['species','COG_code','proteins','COG_annotated_denominator'],[[s,c,cog[s][c],coverage[s]['COG']] for s in order for c in codes]);fig,ax=plt.subplots(figsize=(15,7));im=ax.imshow(cog_matrix,cmap='YlGnBu',aspect='auto');ax.set_xticks(range(len(codes)),codes);ax.set_yticks(range(n),order);ax.set_xlabel('COG category code (multi-label; category S retained)');fig.colorbar(im,ax=ax,shrink=.8,label='% of COG-annotated proteins')
    gallery.save(fig,'15_cog_categories','COG category composition','COG 多标签按字母拆分，同一蛋白在每个字母下最多计一次；分母为该物种具有 COG 注释的蛋白数。各类别相加可超过 100%。保留 S 等代码，不擅自补充未提供的功能名称。')
    # 16,17 annotation frequency; no enrichment claim
    for counter,name,title,label in [(go,'16_go_frequency','Most frequent GO annotations','GO ID'),(ko,'17_kegg_ko_frequency','Most frequent KEGG orthology annotations','KEGG KO ID')]:
        ordered_terms=sorted(counter.items(),key=lambda q:(-q[1],q[0]));table(tabs/(name+'.tsv'),[label,'distinct_query_proteins'],ordered_terms);topterms=ordered_terms[:20];fig,ax=plt.subplots(figsize=(13,9));ax.barh(range(len(topterms)),[v for _,v in topterms],color='#517FA4' if name.startswith('16') else '#228C83');ax.set_yticks(range(len(topterms)),[k for k,v in topterms]);ax.invert_yaxis();ax.set_xlabel('Distinct annotated input proteins (not enrichment)');ax.set_xlim(0,max(v for _,v in topterms)*1.14)
        for i,(term,v) in enumerate(topterms):ax.text(v+max(q for _,q in topterms)*.01,i,f'{v:,}',va='center',fontsize=9)
        gallery.save(fig,name,title,'按不同输入蛋白计数的注释频数，非富集分析。一个蛋白可属于多个条目；GO 未传播到祖先节点；没有从外部数据库推断缺失的名称或本体层级。')
    summary=dict(species=n,input_proteins=sum(totals.values()),assigned_proteins=int(assigned.sum()),unassigned_proteins=int(unassigned.sum()),orthogroups=len(ids),universal_orthogroups=int(np.sum(occ==n)),strict_single_copy_orthogroups=len(computed_single),single_species_orthogroups=int(np.sum(occ==1)),nonempty_intersections=len(inter),upset_top_patterns=len(top),upset_coverage=coverage_top,cafe_families=len(cafe_ids),cafe_time_unit='artificial_units',cafe_scope='engineering_demo_only',annotation_rows=sum(c['Annotation'] for c in coverage.values()),gene_go_pairs=pairs,unique_GO_terms=len(go),unique_KO_terms=len(ko),figures=len(gallery.items))
    gallery.close(summary)
    return summary,gallery.items,paths


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',type=Path,default=ROOT/'config/plotting-basal.json');parser.add_argument('--runs',type=Path,default=ROOT/'runs');args=parser.parse_args()
    config=json.loads(args.config.read_text());source=(ROOT/config['run']).resolve(strict=True);args.runs.mkdir(parents=True,exist_ok=True)
    work=Path(tempfile.mkdtemp(prefix='basal-plots-'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')+'-',dir=args.runs)).resolve();dump(work/'config.json',config)
    state=dict(status='running',workdir=str(work),source_run=str(source),started_utc=datetime.now(timezone.utc).isoformat());dump(work/'manifest.json',state);print('WORKDIR='+str(work),flush=True)
    try:
        configure();summary,items,paths=build(config,work,source)
        input_paths={Path(v) for group in json.loads((source/'report.json').read_text())['replicates'][0]['artifacts'].values() for v in group.values()}
        # gene_go.tsv is already independently validated against parsed annotations; hash source receipts rather than re-reading the 0.55GB mapping.
        input_paths.discard(next(p for p in input_paths if p.name=='gene_go.tsv'))
        input_paths.update([source/'report.json',source/'inputs/audit.json',source/'inputs/tree-provenance.json',source/'inputs/CAFE_SYNTHETIC_TEST_ONLY.nwk',Path(__file__),args.config.resolve()])
        cafe_dir=next(p for p in input_paths if p.name=='Base_change.tab').parent
        input_paths.update([cafe_dir/'Base_report.cafe',cafe_dir/'Base_clade_results.txt',source/'replicate-1/annotation.json'])
        state.update(status='passed',summary=summary,figures=items,input_sha256={str(p):digest(p) for p in sorted(input_paths)},versions={n:importlib.metadata.version(n) for n in ['matplotlib','matplotlib-venn','numpy','biopython','pillow']},python=platform.python_version())
        shutil.copy2(Path(__file__),work/'plotting-source.py')
    except BaseException as error:
        state.update(status='failed',error=str(error) or type(error).__name__);raise
    finally:
        state['finished_utc']=datetime.now(timezone.utc).isoformat();dump(work/'manifest.json',state)
    print(json.dumps(dict(status=state['status'],workdir=str(work),summary=state['summary']),indent=2))

if __name__=='__main__':main()
