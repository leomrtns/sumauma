"""Benchmark simulation against analytical limits and an external INDELible.

Run PYTHONPATH=build/python python benchmarks/simulator.py build/sim-check
  --indelible /absolute/path/to/indelible --replicates 300
The output directory must be new. External source/build instructions and the
model definitions are in docs/simulation.md. No third-party code is bundled.
"""
import argparse
from hashlib import sha256
import json
from math import exp, sqrt
from pathlib import Path
from statistics import mean, stdev
import subprocess
from time import perf_counter, process_time
import platform

from sumauma.simulation import StateModel, LengthModel, simulate
from datasets import fingerprint



def fasta(path):
    """Read reference output, discarding its whitespace padding and letter case."""
    rows = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            if name in rows:
                raise ValueError('repeated reference identifier')
            rows[name] = ''
        elif line.strip():
            if name is None:
                raise ValueError('reference data before header')
            rows[name] += ''.join(line.split()).upper()
    return rows


def statistics(rows, root, root_length):
    """Measure true root survival and endpoint changes on inherited sites.

    These use retained homology rather than an alignment inferred from data.
    External and local results are converted to this same root/tip layout.
    """
    if sum(x != '-' for x in root) != root_length or set(rows) != {'A','B'}:
        raise ValueError('unexpected reference root or leaf names')
    if any(len(row) != len(root) for row in rows.values()):
        raise ValueError('reference ancestral and tip coordinates differ')
    metrics = {}
    for name, row in rows.items():
        inherited = [(a,b) for a,b in zip(root,row) if a != '-' and b != '-']
        metrics['length_'+name] = sum(x != '-' for x in row)
        metrics['survival_'+name] = len(inherited)/root_length
        metrics['mismatch_'+name] = sum(a != b for a,b in inherited)/len(inherited) if inherited else 0
        metrics['inserted_'+name] = sum(a == '-' and b != '-' for a,b in zip(root,row))
    metrics['shared'] = sum(a != '-' and b != '-' for a,b in zip(rows['A'],rows['B']))
    metrics['columns'] = sum(a != '-' or b != '-' for a,b in zip(rows['A'],rows['B']))
    return metrics


def local_metrics(result, length):
    """Add the true root to the leaf projection solely for benchmark coordinates."""
    root_id = next(i for i,(parent,_,_) in enumerate(result.tree) if parent == -1)
    alphabet = result.model.alphabet
    root_sites = {site.identifier: alphabet[site.state] for site in result.nodes[root_id]}
    root = ''.join(root_sites.get(identifier,'-') for identifier in result.order)
    rows = {name: ''.join('-' if x is None else x for x in row)
            for name,row in result.alignment(include_extinct=True).items()}
    return statistics(rows,root,length)


def summary(values):
    """Standard errors use independent families, allowing correlated indel sites."""
    return {'mean':mean(values), 'se':stdev(values)/sqrt(len(values)) if len(values)>1 else 0}


def ks_distance(first, second):
    """Descriptive two-sample empirical CDF distance, with ties pooled together."""
    first,second=sorted(first),sorted(second)
    i=j=0
    maximum=0
    for x in sorted(set(first+second)):
        while i<len(first) and first[i]<=x:
            i+=1
        while j<len(second) and second[j]<=x:
            j+=1
        maximum=max(maximum,abs(i/len(first)-j/len(second)))
    return maximum


def compare(local, external):
    rows={}
    for key in local[0]:
        a,b=([row[key] for row in group] for group in (local,external))
        left,right=summary(a),summary(b)
        error=sqrt(left['se']**2+right['se']**2)
        difference=left['mean']-right['mean']
        z=difference/error if error else 0 if abs(difference)<1e-12 else None
        rows[key]=dict(local=left,external=right,difference=difference,z=z,ks=ks_distance(a,b),
                       within_4_5_se=(abs(z)<=4.5 if z is not None else False))
    return rows


def external_run(binary, folder, name, model, duration, length, insert, delete, lengths, reps, seed):
    """Run one batch using the declared USER indel law and retained ancestors."""
    folder.mkdir()
    kind='NUCLEOTIDE' if model=='jc' else 'AMINOACID'
    submodel='JC' if model=='jc' else 'WAG'
    control=(f'[TYPE] {kind} 1\n[SETTINGS]\n[output] FASTA\n[ancestralprint] NEW\n'
             f'[fileperrep] TRUE\n[insertaslowercase] FALSE\n[randomseed] {seed}\n'
             f'[MODEL] m\n[submodel] {submodel}\n[indelmodel] USER lengths.txt\n'
             f'[insertrate] {insert}\n[deleterate] {delete}\n'
             f'[TREE] t (A:{duration[0]},B:{duration[1]});\n'
             f'[PARTITIONS] p [t m {length}]\n[EVOLVE] p {reps} sample\n')
    (folder/'control.txt').write_text(control)
    (folder/'lengths.txt').write_text(' '.join(format(p,'.17g') for p in lengths.probabilities)+'\n')
    start=perf_counter()
    with (folder/'run.log').open('w') as output:
        subprocess.run([str(binary),'-q','control.txt'],cwd=folder,stdout=output,stderr=subprocess.STDOUT,
                       check=True,timeout=600)
    wall=perf_counter()-start
    values=[]
    for i in range(1,reps+1):
        tips=fasta(folder/f'sample_TRUE_{i}.fas')
        ancestors=fasta(folder/f'sample_ANCESTRAL_{i}.fas')
        values.append(statistics(tips,ancestors['ROOT'],length))
    return values,wall,sha256(control.encode()).hexdigest()


def run(args):
    if args.replicates<20 or args.length<20:
        raise ValueError('use at least 20 replicates and root length 20')
    args.output.mkdir(parents=True,exist_ok=False)
    binary=args.indelible.resolve(strict=True) if args.indelible else None
    cases=[('jc-short','jc',(.05,.1),0,0,LengthModel()),
           ('jc-long','jc',(.6,1.0),0,0,LengthModel()),
           ('single-insert','jc',(.4,.7),.12,0,LengthModel()),
           ('single-delete','jc',(.4,.7),0,.12,LengthModel()),
           ('jc-blocks','jc',(.2,.35),.08,.10,LengthModel.geometric(3,20)),
           ('wag-blocks','wag',(.2,.35),.08,.10,LengthModel.geometric(3,20))]
    report=dict(python=platform.python_version(),platform=platform.platform(),replicates=args.replicates,
                root_length=args.length,seed=args.seed,reference_revision=args.reference_revision,
                external_sha256=fingerprint(binary)['sha256'] if binary else None,
                cases={},interpretation='Independent-replicate means and descriptive CDF distances. '
                'Local wall excludes file output; external wall includes reference file output. '
                '4.5 combined SE is a diagnostic threshold, not proof of equivalence.')
    failed=[]
    for index,(name,model,times,insertion,deletion,lengths) in enumerate(cases):
        clock=StateModel.equal() if model=='jc' else StateModel.protein('wag')
        start=perf_counter()
        cpu_start=process_time()
        samples=[]
        for rep in range(args.replicates):
            simulated=simulate(f'(A:{times[0]},B:{times[1]});',model=clock,root_length=args.length,
                               insertion_rate=insertion,deletion_rate=deletion,insertion_lengths=lengths,
                               seed=args.seed+index*100000+rep)
            samples.append(local_metrics(simulated,args.length))
        cpu=process_time()-cpu_start
        wall=perf_counter()-start
        output=dict(local_wall_s=wall,local_cpu_s=cpu,
                    local={key:summary([row[key] for row in samples]) for key in samples[0]},
                    insertion_rate=insertion,deletion_rate=deletion,length_pmf=lengths.probabilities,
                    durations=times,rate_matrix=clock.rates,frequencies=clock.frequencies)
        # Analytical length and root survival apply also to overlapping block
        # deletions. Each extant site lies in k starts for a deletion of size k.
        alpha,beta=insertion*lengths.mean,deletion*lengths.mean
        output['analytical']={}
        for label,time in zip(('A','B'),times):
            drift=alpha-beta
            expected=args.length+alpha*time if drift==0 else args.length*exp(drift*time)+alpha*(exp(drift*time)-1)/drift
            output['analytical']['length_'+label]=expected
            output['analytical']['survival_'+label]=exp(-beta*time)
        if binary:
            external,external_wall,digest=external_run(binary,args.output/name,name,model,times,args.length,
                                                      insertion,deletion,lengths,args.replicates,args.seed+index)
            output.update(external_wall_s=external_wall,control_sha256=digest,comparison=compare(samples,external))
            failed.extend(name+':'+metric for metric,row in output['comparison'].items() if not row['within_4_5_se'])
            print(name,f'local {wall:.3f}s external {external_wall:.3f}s',
                  'largest |z|',max(abs(row['z']) for row in output['comparison'].values() if row['z'] is not None))
        else:
            print(name,f'local {wall:.3f}s',output['local']['length_A'],output['analytical']['length_A'])
        report['cases'][name]=output
    report['diagnostic_failures']=failed
    (args.output/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    if failed:
        raise ValueError('external mean diagnostics exceeded threshold: '+', '.join(failed))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('output',type=Path)
    parser.add_argument('--indelible',type=Path)
    parser.add_argument('--reference-revision',default='unspecified')
    parser.add_argument('--replicates',type=int,default=300)
    parser.add_argument('--length',type=int,default=200)
    parser.add_argument('--seed',type=int,default=23091)
    try:
        run(parser.parse_args())
    except (ValueError,OSError,subprocess.CalledProcessError,subprocess.TimeoutExpired) as exc:
        parser.error(str(exc))
