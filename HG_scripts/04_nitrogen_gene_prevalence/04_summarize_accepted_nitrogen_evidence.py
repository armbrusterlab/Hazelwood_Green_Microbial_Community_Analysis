#!/usr/bin/env python3
"""Summarize reused nif reviews and new curated-profile/reference screens.

Usage:
    python3 04_summarize_accepted_nitrogen_evidence.py \
        --output-dir /path/to/output_dir \
        --project-dir /path/to/project_dir \
        --screen-dir /path/to/screen_dir \
        --phylogeny-dir /path/to/phylogeny_dir \
        --annotation-runs-dir /path/to/annotation_runs_dir \
        --catalog-dir /path/to/catalog_dir \
        --matrices-dir /path/to/matrices_dir

Requirements:
    Python 3 and the scientific packages imported by this script.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Summarize reused nif reviews and new curated-profile/reference screens.')
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--project-dir", required=True, help='Root of the original input project layout; does not select output locations.', metavar="PATH")
    parser.add_argument("--screen-dir", required=True, help='Screen dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--phylogeny-dir", required=True, help='Phylogeny dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--annotation-runs-dir", required=True, help='Annotation runs dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--catalog-dir", required=True, help='Catalog dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--matrices-dir", required=True, help='Matrices dir with the original workflow files.', metavar="PATH")
    return parser

_cli = build_parser().parse_args()



import csv, re, itertools, collections, math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from Bio import SeqIO
BASE = _hg_Path(_cli.output_dir); ROOT = _hg_Path(_cli.project_dir)
SCR = _hg_Path(_cli.screen_dir)
OLD = _hg_Path(_cli.phylogeny_dir)
RUNS = _hg_Path(_cli.annotation_runs_dir)
CAT = _hg_Path(_cli.catalog_dir)
MAT = _hg_Path(_cli.matrices_dir)
GENES='nifH nifD nifK nifE nifN nifB nrfA nrfH nrfB narG narH narI napA napB'.split()
KO=dict(zip('K02585 K02592 K03385 K15876 K00370 K00371 K00374 K02567 K02568'.split(),'nifB nifN nrfA nrfH narG narH narI napA napB'.split()))

def read(path):
    with Path(path).open() as h:return list(csv.DictReader(h,delimiter='\t'))
def write(name,rows,fields=None):
    fields=fields or list(rows[0])
    with (BASE/name).open('w',newline='') as h:
        w=csv.DictWriter(h,fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def truth(s):return str(s).lower() in ('true','1')
def pid(q):return q.split('__',1)
def union(intervals):
    out=[]
    for a,b in sorted(intervals):
        if out and a<=out[-1][1]+1:out[-1]=(out[-1][0],max(b,out[-1][1]))
        else:out.append((a,b))
    return sum(b-a+1 for a,b in out)

def main():
    cat={r['species_cluster_id']:r for r in read(CAT/'species_catalog.tsv')}
    tax={r['species_cluster_id']:r for r in read(CAT/'species_cluster_gtdb_taxonomy.tsv')}
    members={r['mag_id']:r for r in read(CAT/'mag_to_species_cluster.tsv')}
    assert len(cat)==375
    proteins={}; coords={}; cds=collections.defaultdict(list)
    for spc in sorted(cat):
        for rec in SeqIO.parse(RUNS/spc/'proteins.faa','fasta'):
            q=spc+'__'+rec.id; proteins[q]=str(rec.seq).rstrip('*')
            t=rec.description.split(' # '); partial=re.search(r'partial=(\d\d)',rec.description).group(1)
            coords[q]=(rec.id.rsplit('_',1)[0],int(t[1]),int(t[2]),int(t[3]),partial)
        with (RUNS/spc/'genes.gff').open() as h:
            for line in h:
                if line.startswith('#'):continue
                t=line.rstrip().split('\t')
                if len(t)==9 and t[2]=='CDS':cds[spc,t[0]].append((int(t[3]),int(t[4]),t[6]))
    refs={r.id:r for f in ['reviewed_nrf_and_controls.faa','reviewed_accessory_and_nitrate_controls.faa'] for r in SeqIO.parse(BASE/'resources'/f,'fasta')}
    def refgene(rid):
        m=re.search(r'GN=(\S+)',refs[rid].description);return m.group(1).lower() if m else 'unknown'
    matches=collections.defaultdict(list)
    for name in ['reference_matches.tsv','accessory_reference_matches.tsv']:
        if not (SCR/name).exists():continue
        with (SCR/name).open() as h:
            for line in h:
                t=line.split();q,r=t[:2]
                matches[q].append(dict(ref=r,gene=refgene(r),identity=float(t[2]),qcov=(int(t[5])-int(t[4])+1)/int(t[10]),rcov=(int(t[7])-int(t[6])+1)/int(t[11]),evalue=float(t[8]),bits=float(t[9])))
    for rr in matches.values():rr.sort(key=lambda r:-r['bits'])
    def best(q,genes):return next((r for r in matches[q] if r['gene'] in {g.lower() for g in genes}),None)
    evidence=[]
    def add(q,gene,status,method,reason,score='',threshold='',modelcov='',querycov='',subtype='',reference='',related=''):
        spc,protein=pid(q);contig,start,end,strand,partial=coords[q];seq=proteins[q]
        r=dict(species_cluster_id=spc,gene=gene,protein_id=protein,status=status,validation=method,reason=reason,subtype=subtype,related_homolog=related,contig=contig,start=start,end=end,strand=strand,partial_flag=partial,length_aa=len(seq),CXXCH_count=len(re.findall('C..CH',seq)),CXXCK_count=len(re.findall('C..CK',seq)),score=score,threshold=threshold,model_coverage=modelcov,query_coverage=querycov,reference=reference,reference_identity_pct='',reference_query_coverage='',reference_coverage='')
        hit=best(q,{gene})
        if hit:r.update(reference=hit['ref'],reference_identity_pct=hit['identity'],reference_query_coverage=hit['qcov'],reference_coverage=hit['rcov'])
        evidence.append(r);return r
    # Keep the exact prior HDKE sequences and their independently reviewed decisions.
    hd={(r['genome_id'],r['protein_id'],r['gene']):r for r in read(OLD/'nifHDK_reliability/nifHDK_reliability.tsv')}
    er={(r['genome_id'],r['protein_id'],r['gene']):r for r in read(OLD/'exploratory_gene_trees/orthology_review.tsv')}
    for r in read(OLD/'sequence_review/sequence_eligibility.tsv'):
        key=(r['genome_id'],r['protein_id'],r['gene']);q=r['genome_id']+'__'+r['protein_id'];g=r['gene']
        if g in ('nifH','nifD','nifK'):
            z=hd[key];family=z['broad_family_status'];status='ambiguous'
            if family=='alternative_nonnitrogenase_homolog_affinity_supported':status='related homolog'
            elif family.startswith('nitrogenase_') and family.endswith('_family_supported'):
                status='confident' if z['sequence_integrity_status']=='review_pass' else 'partial'
                if z['repeated_core']=='True':status='ambiguous'
            reason=';'.join(filter(None,[family,z['new_sequence_issue'],z['individual_exclusion_or_uncertainty']]))
            add(q,g,status,'existing curated-reference trees, diagnostic residues, CDS integrity',reason,r['score'],r['threshold'],querycov=r['expected_KO_aligned_protein_fraction'],subtype=z['subtype_status'],reference=z['broad_reference_IDs'],related='NflH/IsrH-related' if status=='related homolog' else '')
        elif g=='nifE':
            z=er[key];support=z['placement_status'].startswith('supported_')
            status='confident' if support and truth(r['sequence_quality_pass']) else ('partial' if support and r['prodigal_partial']!='00' else 'ambiguous')
            add(q,g,status,'existing KOfam and scaffold-paralog reference tree',z['placement_status']+';'+z['unresolved_reasons'],r['score'],r['threshold'],subtype='NifE reference affinity supported' if z['placement_status']=='supported_nifE_reference_affinity' else 'NifE versus VnfE unresolved')
    # Collapse HMM domains to one protein/model record; retain meaningful near-threshold candidates.
    thresholds={r['knum']:r for r in read(BASE/'resources/ko_list')}
    dom=collections.defaultdict(list)
    with (SCR/'profile_domains.domtbl').open() as h:
        for line in h:
            if line.startswith('#'):continue
            t=line.split();q=t[0];model=t[3]
            if model in KO:dom[q,model].append(t)
    passed=collections.defaultdict(set)
    for (q,model),ds in dom.items():
        th=thresholds[model];score=max(float(t[13] if th['score_type']=='domain' else t[7]) for t in ds)
        if score>=float(th['threshold']):passed[q].add(KO[model])
    for (q,model),ds in dom.items():
        g=KO[model];th=thresholds[model];cut=float(th['threshold'])
        score=max(float(t[13] if th['score_type']=='domain' else t[7]) for t in ds)
        mc=union([(int(t[15]),int(t[16])) for t in ds])/int(ds[0][5]);qc=union([(int(t[17]),int(t[18])) for t in ds])/int(ds[0][2])
        if score<.8*cut or mc<.3:continue
        seq=proteins[q];partial=coords[q][4];status='confident';reasons=[]
        if score<cut:status='ambiguous';reasons.append('below adaptive KO threshold')
        elif partial!='00':status='partial';reasons.append('partial CDS prediction')
        elif qc<.6:status='ambiguous';reasons.append('limited query coverage; fusion/domain architecture unresolved')
        elif mc<.5:
            rhit=best(q,{g})
            if not rhit or rhit['identity']<30 or min(rhit['qcov'],rhit['rcov'])<.7:
                status='ambiguous';reasons.append('limited model coverage without full-length reference support')
        if '*' in seq or 'X' in seq:status='ambiguous';reasons.append('internal stop or ambiguous residue')
        if len(passed[q])>1:status='ambiguous';reasons.append('multiple target KO assignments: '+','.join(sorted(passed[q])))
        if g=='nifN' and any(x['species_cluster_id']+'__'+x['protein_id']==q and x['gene']=='nifK' and x['status'] in ('confident','partial') for x in evidence):
            status='related homolog';reasons.append('same protein independently reviewed as nitrogenase K; not an additional NifN detection')
        if g=='nifB' and not re.search('C...C..C',seq):status='ambiguous';reasons.append('canonical radical-SAM CxxxCxxC motif not detected')
        if g in ('nrfA','nrfH'):
            nheme=len(re.findall('C..C[HK]',seq));expected=5 if g=='nrfA' else 4
            if nheme!=expected:
                if status=='confident':status='ambiguous'
                reasons.append(f'{nheme} heme-binding motifs; expected {expected}')
            hit=best(q,{g});control=best(q,{'napC','cymA','hao','nirM','nrfB'} if g=='nrfH' else {'hao','nrfB'})
            if control and (not hit or control['bits']>=.9*hit['bits']):status='ambiguous';reasons.append('related cytochrome reference competes')
            if g=='nrfA' and not re.search('C..CK',seq):
                hit=best(q,{'nrfA'})
                if nheme==5 and hit and hit['identity']>=30 and min(hit['qcov'],hit['rcov'])>=.7:
                    reasons.append('five-CXXCH NrfA variant; reviewed-reference family support; activity not assessed')
                else:
                    reasons.append('active-site motif unresolved without sufficient reviewed-reference support')
                    status='ambiguous'
        if g=='napB' and len(re.findall('C..CH',seq))!=2:
            status='ambiguous';reasons.append('NapB diheme architecture unresolved')
        if g=='narG':reasons.append('KO also includes NxrA; nitrate direction unresolved without specific reference support')
        if g=='narH':reasons.append('KO also includes NxrB')
        hit=best(q,{g,'narZ'} if g=='narG' else {g})
        control=best(q,{'nxrA','dmsA','torA'} if g=='narG' else {'nxrB'} if g=='narH' else {'nifK','vnfK'} if g=='nifN' else {'dmsA','torA','narB','nasA','nasC'} if g=='napA' else set())
        if g in ('narG','narH'):
            status='ambiguous';reasons.append('Nar versus Nxr not resolved by this curated profile; no reviewed Nxr control available')
        if control and (not hit or control['bits']>=.9*hit['bits']) and status!='related homolog':status='ambiguous';reasons.append('competing reviewed homolog')
        add(q,g,status,'new KOfam adaptive threshold; motif/reference checks',';'.join(reasons) or 'profile and integrity checks passed',score,cut,round(mc,4),round(qc,4),subtype='NarG/NxrA family' if g=='narG' else 'NarH/NxrB family' if g=='narH' else '')
    # NrfH: reviewed Wolinella NrfH, NapC controls and tetraheme architecture.
    # Reuse historical KOfam calls as supporting evidence, without substituting new thresholds.
    for q in list(matches):
        hit=best(q,{'nrfH'})
        if not hit or hit['identity']<25 or hit['evalue']>1e-8 or min(hit['qcov'],hit['rcov'])<.5:continue
        control=best(q,{'napC','cymA','nrfB','hao','nirM'})
        nheme=len(re.findall('C..CH',proteins[q]))
        status='confident';reason='reviewed NrfH similarity and tetraheme architecture'
        if hit['identity']<30 or min(hit['qcov'],hit['rcov'])<.7:status='ambiguous';reason='limited reference similarity/coverage'
        if nheme!=4:status='ambiguous';reason='tetraheme architecture unresolved'
        if coords[q][4]!='00' and status=='confident':status='partial'
        if control and control['bits']>=.9*hit['bits']:status='ambiguous';reason='NapC/related cytochrome reference competes'
        add(q,'nrfH',status,'reviewed NrfH versus cytochrome controls; heme motifs',reason,score=hit['bits'])
    # NrfB lacks a target KO here: reviewed-reference similarity plus pentaheme architecture.
    for q,rr in matches.items():
        hit=best(q,{'nrfB'})
        if not hit or hit['identity']<30 or hit['evalue']>1e-8 or hit['qcov']<.5 or hit['rcov']<.3:continue
        control=best(q,{'nrfA','nrfH','napC','cymA','hao','nirM'});seq=proteins[q]
        status='confident';reason='reviewed NrfB match with pentaheme architecture'
        if hit['identity']<35:status='ambiguous';reason='limited reviewed-reference identity'
        elif min(hit['qcov'],hit['rcov'])<.7:status='partial';reason='incomplete reference coverage'
        if len(re.findall('C..CH',seq))!=5:status='ambiguous';reason='pentaheme CXXCH architecture unresolved'
        if coords[q][4]!='00' and status=='confident':status='partial'
        if control and control['bits']>=.9*hit['bits']:status='ambiguous';reason='competing related cytochrome reference'
        add(q,'nrfB',status,'reviewed-reference BLAST and heme motifs',reason,score=hit['bits'])
    # Nar/Nap results are needed specifically in NrfA candidate carriers.
    nrf_spcs={r['species_cluster_id'] for r in evidence if r['gene']=='nrfA'}
    evidence=[r for r in evidence if r['gene'] not in ('narG','narH','narI','napA','napB') or r['species_cluster_id'] in nrf_spcs]
    evidence.sort(key=lambda r:(r['species_cluster_id'],GENES.index(r['gene']),r['protein_id']))
    # Link existing NCycDB/KOfam annotations through unchanged canonical coordinates/sequences.
    manifests={r['matrix_mag_id']:r for r in read(ROOT/'site_global_mag_mapping/08_canonical_mag_proteins/canonical_mag_manifest.tsv')}
    wanted=collections.defaultdict(list)
    for r in evidence:
        wanted[r['species_cluster_id']].append(r)
        r['existing_annotation_support']=''
    canonical_links={}
    for spc,rows in wanted.items():
        manifest=manifests[cat[spc]['representative_mag_id']]
        positions={(r['contig'],r['start'],r['end'],r['strand']):r for r in rows}
        for rec in SeqIO.parse(manifest['canonical_fasta'],'fasta'):
            t=rec.description.split(' # ')
            key=(rec.id.rsplit('_',1)[0],int(t[1]),int(t[2]),int(t[3]))
            if key in positions:
                r=positions[key];q=spc+'__'+r['protein_id']
                if str(rec.seq).rstrip('*')==proteins[q]:canonical_links[manifest['MAG'],rec.id]=(spc,r['protein_id'])
    support=collections.defaultdict(set)
    for filename in ['ALL_ncyc_annotations.tsv','ALL_kegg_annotations.tsv']:
        for r in read(ROOT/'site_global_mag_mapping/09_canonical_mag_annotations'/filename):
            key=canonical_links.get((r['MAG'],r['original_protein_id']))
            if key:support[key].add(r['database']+':'+r['family'])
    for r in evidence:r['existing_annotation_support']=';'.join(sorted(support[r['species_cluster_id'],r['protein_id']]))
    write('gene_evidence.tsv',evidence)
    by=collections.defaultdict(list)
    for r in evidence:by[r['species_cluster_id'],r['gene']].append(r)
    def state(spc,g):
        ss={r['status'] for r in by[spc,g]}
        return next((s for s in ['confident','partial','ambiguous'] if s in ss),'not detected')
    matrix=[dict(species_cluster_id=s,**{g:state(s,g) if g not in ('narG','narH','narI','napA','napB') or s in nrf_spcs else 'not assessed (no nrfA candidate)' for g in GENES}) for s in sorted(cat)]
    write('gene_presence_matrix.tsv',matrix)
    # Explicit GFF-based adjacency, independent of co-occurrence in the MAG.
    organization=[]
    for spc in sorted(cat):
        candidates=[r for r in evidence if r['species_cluster_id']==spc and r['status'] in ('confident','partial','ambiguous')]
        for a,b in itertools.combinations(candidates,2):
            if a['contig']!=b['contig'] or a['gene']==b['gene']:continue
            a,b=sorted([a,b],key=lambda r:r['start']);gap=b['start']-a['end']-1
            if gap>20000:continue
            inter=sum(x>a['start'] and y<b['end'] and (x,y) not in [(a['start'],a['end']),(b['start'],b['end'])] for x,y,_ in cds[spc,a['contig']])
            organization.append(dict(species_cluster_id=spc,contig=a['contig'],left_gene=a['gene'],left_protein=a['protein_id'],left_status=a['status'],right_gene=b['gene'],right_protein=b['protein_id'],right_status=b['status'],left_start=a['start'],left_end=a['end'],right_start=b['start'],right_end=b['end'],intergenic_bp=gap,intervening_CDS=inter,same_strand=a['strand']==b['strand'],adjacent_CDS=inter==0))
    write('genomic_organization.tsv',organization)
    presence={r['sample_id']:r for r in read(MAT/'sample_by_cluster_presence.tsv')}
    breadth={r['sample_id']:r for r in read(MAT/'sample_by_cluster_covered_fraction_raw.tsv')}
    abundance={r['sample_id']:r for r in read(MAT/'sample_by_cluster_trimmed_mean_filtered_proportions.tsv')}
    coverage={r['sample_id']:r for r in read(MAT/'sample_by_cluster_trimmed_mean_presence_filtered.tsv')}
    meta={r['sample_id']:r for r in read(CAT.parent/'inputs/samples.tsv')}
    samples=list(presence)
    assert len(samples)==37
    for s in samples:
        for spc in cat:assert int(presence[s][spc])==int(float(breadth[s][spc])>=.6)
    def adjacency(spc,genes):
        pairs=[r for r in organization if r['species_cluster_id']==spc and {r['left_gene'],r['right_gene']}<=set(genes) and truth(r['adjacent_CDS']) and truth(r['same_strand']) and r['left_status'] in ('confident','partial') and r['right_status'] in ('confident','partial')]
        if len(genes)==2:return bool(pairs)
        # Three consecutive same-strand CDSs on one contig, containing H,D,K.
        for contig in {r['contig'] for r in pairs}:
            pp=[r for r in pairs if r['contig']==contig]
            for a,b in itertools.combinations(pp,2):
                if len({a['left_protein'],a['right_protein'],b['left_protein'],b['right_protein']})==3 and {a['left_gene'],a['right_gene'],b['left_gene'],b['right_gene']}==set(genes):return True
        return False
    summary=[]
    for spc in sorted(cat):
        member=members[cat[spc]['representative_mag_id']]
        states={g:state(spc,g) for g in GENES};det=[s for s in samples if int(presence[s][spc])]
        ab=[100*float(abundance[s][spc]) for s in samples]
        hdk=all(states[g]=='confident' for g in ['nifH','nifD','nifK'])
        row=dict(species_cluster_id=spc,taxon_label=tax[spc]['plot_label'],gtdb_classification=tax[spc]['classification'],representative_mag_id=cat[spc]['representative_mag_id'],completeness_pct=member['completeness'],contamination_pct=member['contamination'],n_original_mags=cat[spc]['n_original_mags'],assembly_sites=cat[spc]['assembly_sites'],confident_gene_families=';'.join(g for g in GENES if states[g]=='confident'),partial_gene_families=';'.join(g for g in GENES if states[g]=='partial'),ambiguous_gene_families=';'.join(g for g in GENES if states[g]=='ambiguous'),confident_HDK_family_complement=hdk,adjacent_nifHDK=adjacency(spc,['nifH','nifD','nifK']),adjacent_nrfHA=adjacency(spc,['nrfH','nrfA']),nrfA_status=states['nrfA'],detected_samples=len(det),total_samples=len(samples),prevalence_pct=round(100*len(det)/len(samples),2),detected_locations=','.join(sorted({meta[s]['site'] for s in det})),detected_sample_ids=';'.join(det),mean_catalog_relative_abundance_pct=round(np.mean(ab),6),mean_detected_catalog_relative_abundance_pct=round(np.mean([ab[samples.index(s)] for s in det]),6) if det else 0,max_catalog_relative_abundance_pct=round(max(ab),6),nitrate_gene_screen='assessed in nrfA candidate carrier' if spc in nrf_spcs else 'not assessed (no nrfA candidate)',interpretation_note='')
        row['confident_nifHDKENB_complement']=all(states[g]=='confident' for g in GENES[:6])
        row['HDK_subtype_note']=';'.join(sorted({r['subtype'] for g in ['nifH','nifD','nifK'] for r in by[spc,g] if r['status'] in ('confident','partial') and r['subtype']}))
        row['nrfHA_confident_complement']=states['nrfA']==states['nrfH']=='confident'
        row['napAB_confident_complement']=states['napA']==states['napB']=='confident'
        row['narGHI_profile_complement_direction_unresolved']=all(any(r['threshold']!='' and float(r['score'])>=float(r['threshold']) for r in by[spc,g]) for g in ['narG','narH','narI']) if spc in nrf_spcs else 'not assessed'
        if spc=='SPC0077':row['interpretation_note']='Intact Mo-affinity HDK; favored but physically unconfirmed nif-region host assignment; contamination 7.9%.'
        summary.append(row)
    write('representative_summary.tsv',summary)
    carriers=[r for r in summary if r['confident_gene_families'] or r['partial_gene_families'] or r['ambiguous_gene_families']]
    write('carrier_summary.tsv',carriers)
    occurrence=[]
    for r in carriers:
        spc=r['species_cluster_id']
        for s in samples:occurrence.append(dict(species_cluster_id=spc,sample_id=s,location=meta[s]['site'],depth_ft=meta[s]['depth_ft'],MAG_detected=int(presence[s][spc]),covered_fraction=breadth[s][spc],trimmed_mean_coverage=coverage[s][spc],catalog_relative_abundance_pct=100*float(abundance[s][spc])))
    write('carrier_sample_occurrence.tsv',occurrence)
    # Heatmap includes confident/partial target carriers; ambiguous-only cases remain tabulated.
    heat=[r for r in carriers if any(state(r['species_cluster_id'],g) in ('confident','partial') for g in GENES[:9])]
    heat.sort(key=lambda r:(not r['confident_HDK_family_complement'],r['nrfA_status']!='confident',-r['detected_samples'],r['species_cluster_id']))
    data=np.array([[100*float(abundance[s][r['species_cluster_id']]) for s in samples] for r in heat])
    fig,ax=plt.subplots(figsize=(14,max(5,.23*len(heat))))
    im=ax.imshow(np.log10(1+data),aspect='auto',cmap='viridis',vmin=0)
    ax.set_xticks(range(len(samples)),samples,rotation=90,fontsize=7)
    ax.set_yticks(range(len(heat)),[r['taxon_label'] for r in heat],fontsize=7)
    for label,r in zip(ax.get_yticklabels(),heat):
        if r['species_cluster_id'] in ('SPC0077','SPC0350'):label.set_color('#B33A20');label.set_fontweight('bold')
    ax.set_title('Nitrogen-pathway candidate carriers: MAG abundance\nPresence filter: genome breadth ≥60%; ambiguous-only carriers tabulated separately',fontsize=11)
    ax.set_xlabel('Sample');fig.colorbar(im,ax=ax,label='log10(1 + catalog-relative abundance [%])',shrink=.5)
    fig.tight_layout()
    for ext in ['svg','pdf']:fig.savefig(BASE/f'carrier_abundance_heatmap.{ext}',bbox_inches='tight')
    plt.close(fig)
    # Focal comparison is descriptive, using identical criteria across all carriers.
    comparison=[]
    for spc in ['SPC0077','SPC0350']:
        row=dict(next(r for r in summary if r['species_cluster_id']==spc))
        row['prevalence_rank_among_candidate_carriers']=1+sum(r['detected_samples']>row['detected_samples'] for r in carriers)
        row['carrier_denominator']=len(carriers)
        group=[r for r in summary if r['confident_HDK_family_complement']] if spc=='SPC0077' else [r for r in summary if r['nrfA_status']=='confident']
        row['pathway_comparison_group']='confident HDK-family complement' if spc=='SPC0077' else 'confident NrfA carrier'
        row['pathway_group_size']=len(group)
        row['prevalence_rank_in_pathway_group']=1+sum(r['detected_samples']>row['detected_samples'] for r in group)
        row['mean_abundance_rank_in_pathway_group']=1+sum(r['mean_catalog_relative_abundance_pct']>row['mean_catalog_relative_abundance_pct'] for r in group)
        row['selection_basis']=('Adjacent intact Mo-affinity HDK, NifE and NifB support; broad occurrence and high abundance among HDK carriers; unusual Acidimicrobiia affiliation. Host assignment remains qualified.' if spc=='SPC0077' else 'Adjacent reference-supported nrfHA in a high-quality Deinococcota MAG; broad occurrence and high abundance among NrfA carriers. NapA-like evidence remains ambiguous; nitrate-to-ammonium capacity is not established.')
        comparison.append(row)
    write('focal_MAG_comparison.tsv',comparison)
    counts=[dict(gene=g,**{s.replace(' ','_'):sum(any(r['status']==s for r in by[spc,g]) if s=='related homolog' else state(spc,g)==s for spc in cat) for s in ['confident','partial','ambiguous','related homolog']}) for g in GENES]
    write('gene_status_counts.tsv',counts)
    print('Candidate carriers',len(carriers),'heatmap rows',len(heat))
    print('Focal:',[(r['species_cluster_id'],r['confident_gene_families'],r['partial_gene_families'],r['ambiguous_gene_families'],r['detected_samples']) for r in comparison])
    print('Counts:',counts)

if __name__=='__main__':main()
