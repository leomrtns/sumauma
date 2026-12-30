"""Run an evaluation with durable provenance, logs and process measurements.

Example: python benchmarks/run.py simulator generated/sim -- build/results
  --replicates 20 --length 20
This runner captures a workflow; it does not make that workflow production-ready.
"""
import argparse
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from time import perf_counter

from datasets import CATALOGUE, catalogue, fingerprint

ROOT = Path(__file__).resolve().parents[1]


def run(args):
    """Keep failures as measured results, without interpreting logs as success."""
    inputs = [dict(path=str(path.resolve()), **fingerprint(path)) for path in args.input]
    args.output.mkdir(parents=True, exist_ok=False)
    output = args.output.resolve()
    script = Path(__file__).with_name(args.benchmark+'.py').resolve()
    arguments = args.arguments[1:] if args.arguments[:1] == ['--'] else args.arguments
    command = [sys.executable, str(script), *arguments]
    def git(*arguments):
        try:
            result = subprocess.run(['git', '-C', str(ROOT), *arguments], capture_output=True, text=True)
        except OSError:
            return None
        return result.stdout.strip() if result.returncode == 0 else None
    # A source archive need not have Git metadata. Keep that absence explicit.
    try:
        installed_version = importlib.metadata.version('sumauma')
    except importlib.metadata.PackageNotFoundError:
        installed_version = None
    report = dict(schema_version=1, command=command, cwd=str(Path.cwd()),
                  commit=git('rev-parse', 'HEAD'), worktree_changes=git('status', '--porcelain'),
                  script=fingerprint(script), catalogue=fingerprint(CATALOGUE),
                  datasets=catalogue(), inputs=inputs, python=platform.python_version(),
                  platform=platform.platform(), installed_version=installed_version,
                  interpreter=fingerprint(sys.executable), environment={key:os.environ.get(key) for key in
                  ('PYTHONPATH','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS')})
    # Identify the loaded computational binary even in an uninstalled CMake build.
    try:
        from sumauma import _native
        report['native'] = dict(path=_native.__file__, **fingerprint(_native.__file__))
    except ImportError:
        report['native'] = None
    environment = dict(os.environ, SUMAUMA_PROVENANCE_LOG=str(output/'inputs.jsonl'))
    started = perf_counter()
    with (output/'stdout.log').open('wb') as stdout, (output/'stderr.log').open('wb') as stderr:
        child = subprocess.Popen(command, stdout=stdout, stderr=stderr, env=environment)
        if hasattr(os, 'wait4'):
            # Wait for this child specifically, excluding metadata Git commands.
            # CPU includes descendants it waited for; RSS is a single-process
            # high-water mark, never a sum of concurrent workers' memory.
            _, status, usage = os.wait4(child.pid, 0)
            child.returncode = os.waitstatus_to_exitcode(status)
            report.update(cpu_s=usage.ru_utime+usage.ru_stime,
                          maxrss_bytes=int(usage.ru_maxrss*(1 if sys.platform == 'darwin' else 1024)),
                          memory_scope='Largest process RSS, not aggregate tree memory; may include inherited pre-exec memory')
        else:
            child.wait()
            report.update(cpu_s=None, maxrss_bytes=None, memory_scope='Unavailable on this platform')
    report.update(returncode=child.returncode, wall_s=perf_counter()-started)
    report['logs'] = {name:fingerprint(output/name) for name in ('stdout.log','stderr.log')}
    (output/'run.json').write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(output/'run.json')
    return child.returncode


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, action='append', default=[], help='additional local input to fingerprint')
    parser.add_argument('benchmark', choices=('benchmark','globins','profiles','raman','simulator'))
    parser.add_argument('output', type=Path, help='new directory for run.json and logs')
    parser.add_argument('arguments', nargs=argparse.REMAINDER, help='-- followed by workflow arguments')
    try:
        raise SystemExit(run(parser.parse_args()))
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
