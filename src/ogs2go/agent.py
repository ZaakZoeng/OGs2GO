"""Deterministic CLI task recipes. The optional web model is isolated in evidence.py."""
from .core import plan


def compile_request(request):
    if not isinstance(request,dict) or set(request)!={'intent','inputs'} or not isinstance(request['inputs'],dict):
        raise ValueError('Agent request requires exactly intent and inputs')
    intent=request['intent']
    inputs=request['inputs']
    steps=[]
    def step(name,tool,params):
        steps.append(dict(id=name,tool=tool,params=params))
    def ref(name):
        return {'$ref':name}
    def fields(required,optional=()):
        missing=set(required)-inputs.keys()
        extra=inputs.keys()-set(required)-set(optional)
        if missing or extra:
            raise ValueError(f'{intent}: missing={sorted(missing)}, unknown={sorted(extra)}')
    if intent=='compare_species':
        fields(['proteomes'],['threads'])
        step('orthology','orthology.infer',inputs)
        step('distribution','orthology.distribution',dict(counts=ref('orthology.counts')))
    elif intent=='date_species':
        fields(['tree','calibrations','scope','branch_length_units'],['smoothing','model'])
        step('dating','phylogeny.date',inputs)
    elif intent=='node_family_enrichment':
        fields(['proteomes','substitution_tree','calibrations','scope','species','proteins','database','node','direction'],['threads','lambda_value','fdr','smoothing','model'])
        threads=inputs.get('threads',4)
        step('orthology','orthology.infer',dict(proteomes=inputs['proteomes'],threads=threads))
        step('distribution','orthology.distribution',dict(counts=ref('orthology.counts')))
        step('dating','phylogeny.date',dict(tree=inputs['substitution_tree'],calibrations=inputs['calibrations'],scope=inputs['scope'],branch_length_units='substitutions_per_site',smoothing=inputs.get('smoothing',1),model=inputs.get('model','correlated')))
        params=dict(counts=ref('orthology.counts'),tree=ref('dating.time_tree'),provenance=ref('dating.provenance'),scope=inputs['scope'],threads=min(threads,2))
        if 'lambda_value' in inputs:
            params['lambda_value']=inputs['lambda_value']
        step('evolution','families.evolution',params)
        step('selection','families.select',dict(changes=ref('evolution.changes'),family_results=ref('evolution.family_results'),node=inputs['node'],direction=inputs['direction'],fdr=inputs.get('fdr',0.05)))
        step('genes','families.genes',dict(orthogroups=ref('orthology.orthogroups'),families=ref('selection.families'),species=inputs['species']))
        step('annotation','annotation.eggnog',dict(proteins=inputs['proteins'],database=inputs['database'],threads=min(threads,2)))
        step('enrichment','enrichment.go',dict(genes=ref('genes.genes'),background=ref('genes.background'),gene_go=ref('annotation.gene_go')))
    else:
        raise ValueError('Supported intents: compare_species, date_species, node_family_enrichment')
    job=dict(description='Deterministic agent recipe: '+intent,timeout_seconds=3600,steps=steps)
    plan(job)
    return job
