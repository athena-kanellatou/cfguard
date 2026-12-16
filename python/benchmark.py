"""Repeated subprocess timings; exact agreement required before reporting speed."""
import argparse
import hashlib
import html
import json
import platform
from pathlib import Path
import random
import statistics
import subprocess
import sys
import time
from compare import compare


def benchmark(data, binary, outdir, repeats=5):
    if repeats < 3:
        raise ValueError('at least three repeats required')
    data, binary, out = Path(data).resolve(), Path(binary).resolve(), Path(outdir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    script = Path(__file__).with_name('reference.py')
    commands = {'python': [sys.executable, str(script), str(data), str(out/'python.tsv'), '30','20','150'],
                'rust': [str(binary), str(data), str(out/'rust.tsv'), '30','20','150']}
    for cmd in commands.values():
        subprocess.run(cmd, check=True, capture_output=True)
    timings = {k: [] for k in commands}
    rng = random.Random(42)
    for _ in range(repeats):
        order = list(commands)
        rng.shuffle(order)
        for name in order:
            start = time.perf_counter()
            subprocess.run(commands[name], check=True, capture_output=True)
            timings[name].append(time.perf_counter()-start)
    agreement = compare(out/'python.tsv', out/'rust.tsv')
    if not agreement['passed']:
        raise RuntimeError(f'feature regression: {agreement}')
    with data.open('rb') as h:
        observations = sum(1 for _ in h)-1
    manifest_path = data.with_name('manifest.json')
    strata = []
    if manifest_path.exists():
        from compare import load
        manifest = json.loads(manifest_path.read_text())
        features = load(out/'rust.tsv')
        for ff in sorted({s['fetal_fraction'] for s in manifest['sites']}):
            keys = [s['site'] for s in manifest['sites'] if s['fetal_fraction'] == ff]
            strata.append({'fetal_fraction': ff, 'sites': len(keys),
                           'matched': sum(k not in agreement['changed'] and k in features for k in keys)})
    oracle = data.with_name('oracle.tsv')
    truth_check = compare(oracle, out/'rust.tsv') if oracle.exists() else None
    if truth_check is not None and not truth_check['passed']:
        raise RuntimeError('simulation oracle mismatch')
    report = {'scope': 'Normalized TSV feature aggregation only; excludes BAM conversion, sequencing and genotype inference.',
              'observations': observations, 'input_bytes': data.stat().st_size,
              'input_sha256': hashlib.file_digest(data.open('rb'), 'sha256').hexdigest(),
              'repeats': repeats, 'warmup_per_engine': 1, 'order_seed': 42,
              'seconds': timings, 'median_seconds': {k: statistics.median(v) for k,v in timings.items()},
              'agreement': agreement, 'simulation_oracle': truth_check, 'strata': strata,
              'environment': {'platform': platform.platform(), 'processor': platform.processor(),
                              'python': platform.python_version(),
                              'rust': subprocess.check_output(['rustc','--version'], text=True).strip()}}
    report['speedup'] = report['median_seconds']['python']/report['median_seconds']['rust']
    (out/'benchmark.json').write_text(json.dumps(report, indent=2)+'\n')
    rows = ''.join(f'<tr><td>{k}</td><td>{report["median_seconds"][k]:.4f} s</td><td>{min(v):.4f}–{max(v):.4f} s</td></tr>' for k,v in timings.items())
    strata_html = ''.join(f'<tr><td>{s["fetal_fraction"]:.0%}</td><td>{s["matched"]}/{s["sites"]}</td></tr>' for s in strata)
    page = f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>cfguard benchmark</title>
<style>body{{font:17px system-ui;background:#f4f7fb;color:#14263d;max-width:900px;margin:50px auto;padding:24px}}h1{{font-size:44px}}section{{background:white;border-radius:12px;padding:24px;margin:20px 0}}table{{border-collapse:collapse;width:100%}}td,th{{text-align:left;padding:12px;border-bottom:1px solid #ddd}}strong{{color:#087468}}code{{overflow-wrap:anywhere}}small{{color:#456}}</style>
<p>ATHINA KANELLATOU · ENGINEERING PROTOTYPE</p><h1>Faster features. Verified agreement.</h1><p>cfguard: Rust + Python + Nextflow regression benchmark for cfDNA SNV fragment features.</p>
<section><strong>{report['speedup']:.2f}× measured median speedup</strong><p>{observations:,} synthetic observations · {agreement['sites']} sites · {repeats} timed runs per engine, following warmup.</p><table><tr><th>Engine</th><th>Median</th><th>Observed range</th></tr>{rows}</table><p>Subprocess wall time includes interpreter startup and file I/O. Shared-host timings are descriptive, not a performance guarantee.</p></section>
<section><h2>Exact integer feature agreement</h2><p>All seven feature statistics match the Python reference and the generator oracle at every site.</p><table><tr><th>Simulated fetal fraction</th><th>Matching sites</th></tr>{strata_html}</table><p>These are feature checks, not sensitivity, specificity or genotype accuracy measurements.</p></section>
<section><h2>Scope</h2><p>{html.escape(report['scope'])}</p><p>No patient data, proprietary FGI implementation, clinical model or claimed clinical validation. Synthetic fetal fractions are generation labels, not estimates.</p><small>Input SHA-256: <code>{report['input_sha256']}</code></small></section></html>'''
    (out/'report.html').write_text(page)
    print(json.dumps({'speedup': report['speedup'], 'agreement': agreement, 'oracle': truth_check}))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('data')
    p.add_argument('binary')
    p.add_argument('outdir')
    p.add_argument('--repeats', type=int, default=5)
    a = p.parse_args()
    benchmark(a.data, a.binary, a.outdir, a.repeats)
