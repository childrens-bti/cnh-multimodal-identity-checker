#!/usr/bin/env python3
"""Regression checks for PR #5; requires cwltool, PyYAML and Node.js."""
import json
from pathlib import Path
import subprocess
import tempfile

import yaml

ROOT = Path(__file__).resolve().parents[2]


def run_cwl(tool, job, directory, success=True, message=None):
    directory.mkdir()
    job_path = directory / 'job.json'
    job_path.write_text(json.dumps(job))
    result = subprocess.run(
        ['cwltool', '--no-container', '--outdir', str(directory / 'out'),
         str(tool), str(job_path)], capture_output=True, text=True)
    assert (result.returncode == 0) == success, result.stderr
    if message:
        assert message in result.stderr, result.stderr
    return json.loads(result.stdout) if success else result.stderr


def file(path):
    return {'class': 'File', 'location': path.as_uri()}


with tempfile.TemporaryDirectory(prefix='identity-review-') as tmp:
    tmp = Path(tmp)
    stem = 'a-IlluminaHumanMethylationEPIC'
    valid = {'prefixes': ['a'], 'parquet_basenames': [stem + '-methyl-snps.parquet',
             stem + '-methyl-snp-p-values.parquet'],
             'seq_vcf_basenames': ['BA_A.vcf', 'BS_B.vcf.gz'], 'output_basename': 'run-1.2_ok'}
    preflight_definition = yaml.safe_load((ROOT / 'tools/validate-identity-inputs.cwl').read_text())
    del preflight_definition['requirements']['DockerRequirement']
    preflight = tmp / 'preflight.cwl'
    preflight.write_text(yaml.safe_dump(preflight_definition))
    packed = subprocess.run(['cwltool', '--pack', str(ROOT / 'workflows/multimodal-identity-check.cwl')],
                            capture_output=True, text=True, check=True)
    workflow_definition = json.loads(packed.stdout)

    def remove_containers(value):
        if isinstance(value, dict):
            requirements = value.get('requirements')
            if isinstance(requirements, list):
                value['requirements'] = [r for r in requirements if r.get('class') != 'DockerRequirement']
            for item in value.values():
                remove_containers(item)
        elif isinstance(value, list):
            for item in value:
                remove_containers(item)

    remove_containers(workflow_definition)
    workflow = tmp / 'workflow.cwl'
    workflow.write_text(json.dumps(workflow_definition))
    result = run_cwl(preflight, valid, tmp / 'valid')
    assert result['validated'] is True
    assert result['checked_prefixes'] == ['a']
    cases = [
        ({'output_basename': 'a/b'}, 'output_basename'),
        ({'output_basename': 'run[1]'}, 'output_basename'),
        ({'output_basename': 'run 1'}, 'output_basename'),
        ({'prefixes': []}, 'at least one'),
        ({'prefixes': ['a', 'a']}, 'Duplicate cohort prefix'),
        ({'prefixes': ['a', 'absent']}, 'No supported beta'),
        ({'parquet_basenames': valid['parquet_basenames'] +
          ['b-IlluminaHumanMethylationEPIC-methyl-snps.parquet']}, 'not claimed'),
        ({'parquet_basenames': [stem + '-methyl-snps.parquet']}, 'Missing detection'),
        ({'seq_vcf_basenames': ['BA_A.bcf']}, 'Unsupported VCF'),
        ({'seq_vcf_basenames': ['BA_A.vcf.bgz']}, 'Unsupported VCF'),
    ]
    for i, (changes, message) in enumerate(cases):
        run_cwl(preflight, dict(valid, **changes), tmp / f'bad-{i}', False, message)
    run_cwl(preflight, dict(valid, min_detp=1,
            parquet_basenames=[stem + '-methyl-snps.parquet'], output_basename=''), tmp / 'unmasked')

    # Standalone conversion and comparison must also refuse unsupported VCFs.
    for tool in ['compare-vcfs', 'methyl-snps-to-vcf']:
        definition = yaml.safe_load((ROOT / f'tools/{tool}.cwl').read_text())
        library = definition['requirements']['InlineJavascriptRequirement']['expressionLib'][0]
        js = library + '''
          stage("seq-vcfs", [{basename: "BA_A.vcf"}, {basename: "BS_B.vcf.gz"}]);
          stage("parquets", [{basename: "a.parquet"}]);
          ["BA_A.bcf", "BA_A.vcf.bgz"].forEach(function(n) {
            var rejected = false;
            try { stage("seq-vcfs", [{basename: n}]); } catch(e) { rejected = true; }
            if (!rejected) throw new Error("Accepted " + n);
          });
        '''
        subprocess.run(['node', '-e', js], check=True)

    # Packaged final tool: collect compressed/optional reports, and preserve VCF IDs.
    definition = yaml.safe_load((ROOT / 'tools/prefix-outputs.cwl').read_text())
    del definition['requirements']['DockerRequirement']
    listing = definition['requirements']['InitialWorkDirRequirement']['listing']
    listing[0]['contents'] = {'$include': str(ROOT / 'scripts/04-prefix-outputs.sh')}
    tool_path = tmp / 'prefix.cwl'
    tool_path.write_text(yaml.safe_dump(definition))
    inputs = tmp / 'inputs'
    inputs.mkdir()
    paths = {}
    for name in ['BA_A.bcf.called.vcf', 'a-array_genotypes_hg38.tsv', 'array_rs_sites.bed',
                 'identity_all_matches.tsv.gz', 'identity_opposite_hom_sites.tsv.gz',
                 'identity_array_pairs.tsv.gz']:
        paths[name] = inputs / name
        paths[name].write_bytes(b'unchanged contents\n')
    array = inputs / 'a-array-vcfs'
    (array / 'nested').mkdir(parents=True)
    (array / 'nested/array.vcf').write_text('array contents\n')
    (array / 'empty').mkdir()
    job = {
        'output_basename': 'run-1', 'sequencing_vcfs_in': [file(paths['BA_A.bcf.called.vcf'])],
        'array_vcf_dirs_in': [{'class': 'Directory', 'location': array.as_uri()}],
        'array_genotypes_in': [file(paths['a-array_genotypes_hg38.tsv'])],
        'placed_sites_in': file(paths['array_rs_sites.bed']),
        'all_matches_in': file(paths['identity_all_matches.tsv.gz']),
        'opposite_hom_sites_in': file(paths['identity_opposite_hom_sites.tsv.gz']),
        'array_pairs_in': file(paths['identity_array_pairs.tsv.gz']),
    }
    result = run_cwl(tool_path, job, tmp / 'prefix')
    assert result['sequencing_vcfs'][0]['basename'] == 'BA_A.bcf.called.vcf'
    out = tmp / 'prefix/out'
    assert (out / 'BA_A.bcf.called.vcf').read_bytes() == paths['BA_A.bcf.called.vcf'].read_bytes()
    assert (out / 'run-1_a-array-vcfs/nested/run-1_array.vcf').read_text() == 'array contents\n'
    assert (out / 'run-1_a-array-vcfs/empty').is_dir()
    assert result['array_pairs']['basename'] == 'run-1_identity_array_pairs.tsv.gz'
    del job['array_pairs_in']
    job['sequencing_vcfs_in'] = []
    job['output_basename'] = ''
    result = run_cwl(tool_path, job, tmp / 'empty-prefix')
    assert result['array_pairs'] is None and result['sequencing_vcfs'] == []
    assert result['all_matches']['basename'] == 'identity_all_matches.tsv.gz'
    job['output_basename'] = 'run[1]'
    run_cwl(tool_path, job, tmp / 'bad-final-prefix', False, 'output_basename')

    # A malformed output prefix must stop the full workflow before a caller starts.
    ref = inputs / 'reference.fasta'
    ref.write_text('>chr1\nA\n')
    Path(str(ref) + '.fai').write_text('chr1\t1\t6\t1\t2\n')
    cram = inputs / 'BA_A.cram'
    cram.write_text('not a real CRAM: should never be opened')
    Path(str(cram) + '.crai').write_text('not a real index')
    parquets = []
    for name in valid['parquet_basenames']:
        path = inputs / name
        path.write_text('not real parquet: should never be opened')
        parquets.append(file(path))
    workflow_job = {'reference': file(ref), 'crams': [file(cram)],
                    'prefixes': ['a'], 'parquets': parquets, 'output_basename': 'a/b'}
    log = run_cwl(workflow, workflow_job,
                  tmp / 'workflow-reject', False, 'output_basename')
    assert '[job call_seq' not in log, log
    workflow_job['output_basename'] = 'safe'
    extra = inputs / 'b-IlluminaHumanMethylationEPIC-methyl-snps.parquet'
    extra.write_text('must be rejected before analysis')
    workflow_job['parquets'] = parquets + [file(extra)]
    log = run_cwl(workflow, workflow_job,
                  tmp / 'workflow-unclaimed', False, 'not claimed')
    assert '[job call_seq' not in log, log
    workflow_job['parquets'] = parquets
    workflow_job['output_basename'] = 'safe'
    workflow_job['prefixes'] = ['absent']
    log = run_cwl(workflow, workflow_job,
                  tmp / 'workflow-missing-prefix', False, 'No supported beta')
    assert '[job call_seq' not in log, log

print('CWL review regressions passed')
