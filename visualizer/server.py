"""Local browser interface backed by the project's Python implementations."""
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from time import perf_counter
import argparse
import json
import math
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from frechet_edit import deletions_only, insertions_only, insertions_and_deletions, ordinary_discrete_frechet
from frechet_edit.validation import as_curve

METHODS = {'deletion': deletions_only, 'insertion': insertions_only, 'combined': insertions_and_deletions}
REFERENCE = [[0, 0], [4, 0], [6, 0], [10, 0]]
EXAMPLES = {
    'simple': {'label': 'Simple 2D path with an outlier', 'reference': [[0, 0], [2, 1], [4, 2], [6, 1], [8, 0]], 'editable': [[0, 0.5], [2, 1.5], [4, 5], [4, 2.5], [6, 1.5], [8, 0.5]], 'description': 'Two similar 2D paths, with one stray point above the route. Delete the stray point to bring the paths within one meter.'},
    'identical': {'label': 'Identical paths', 'reference': REFERENCE, 'editable': REFERENCE, 'expected': [0, 0, 0], 'description': 'Both paths already match.'},
    'outlier': {'label': 'One outlier', 'reference': REFERENCE, 'editable': [[0, 0], [4, 0], [5, 4], [6, 0], [10, 0]], 'expected': [1, None, 1], 'description': 'A stray sample sits away from the reference path.'},
    'missing': {'label': 'Missing samples', 'reference': REFERENCE, 'editable': [[0, 0], [10, 0]], 'expected': [None, 1, 1], 'description': 'One inserted point at (5, 0) can cover both missing samples.'},
    'mixed': {'label': 'Outlier + missing', 'reference': REFERENCE, 'editable': [[0, 0], [5, 4], [10, 0]], 'expected': [None, None, 2], 'description': 'Delete the stray sample and insert a point to cover the gap.'},
    'regression': {'label': 'Insertion regression', 'reference': [[0, 0], [5, 0], [10, 0], [0, 0]], 'editable': [[0, 0]], 'expected': [None, 3, 3], 'description': 'The reference doubles back. Insertions must respect traversal order.'},
}

def calculate(example, method, delta, reference=None, editable=None):
    data = EXAMPLES[example] if reference is None and editable is None else {'reference': reference, 'editable': editable}
    reference = as_curve(data['reference'], 'Reference path')
    editable = as_curve(data['editable'], 'Editable path')
    if len(reference) > 30 or len(editable) > 30:
        raise ValueError('Use at most 30 points per path for the step-by-step replay')
    data = {'reference': reference.tolist(), 'editable': editable.tolist()}
    fn = METHODS[method]
    events = []
    # Capture the real solver immediately after each DP cell is finalized.
    def tracer(frame, event, arg):
        if event == 'line' and frame.f_code.co_filename.endswith(('deletion.py', 'insertion.py', 'combined.py')):
            loc = frame.f_locals
            if frame.f_code.co_name in ('deletions_only', '_solve') and 'table' in loc and 'choices' in loc:
                line = frame.f_lineno
                import linecache
                source = linecache.getline(frame.f_code.co_filename, line).strip()
                if source == 'choices[i, j] = action':
                    candidates = [{'action': a, 'cost': None if not math.isfinite(float(v)) else int(v)} for v, a in loc['candidates']]
                    events.append({'i': int(loc['i']), 'j': int(loc['j']), 'value': None if not math.isfinite(float(loc['value'])) else int(loc['value']), 'action': loc['action'], 'candidates': candidates, 'keep_action': loc.get('keep_choices')[loc['i'], loc['j']] if loc['action'] == 'keep' else None})
        return tracer
    start = perf_counter()
    sys.settrace(tracer)
    try:
        result = fn(data['reference'], data['editable'], delta, return_witness=True, return_table=True)
    finally:
        sys.settrace(None)
    elapsed = (perf_counter() - start) * 1000
    table = [[None if not math.isfinite(float(v)) else int(v) for v in row] for row in result.dp_table]
    payload = result.as_dict()
    payload.update({'reference': data['reference'], 'editable': data['editable'], 'delta': delta, 'table': table, 'events': events, 'distance': None if not result.feasible else ordinary_discrete_frechet(data['reference'], result.edited_sigma), 'elapsed_ms': elapsed})
    return payload

class Handler(BaseHTTPRequestHandler):
    def do_GET(self):
        if self.path == '/api/examples':
            self.send_json(EXAMPLES)
        elif self.path in ('/', '/index.html'):
            self.send_bytes((ROOT / 'visualizer' / 'index.html').read_bytes(), 'text/html; charset=utf-8')
        else:
            self.send_error(404)
    def do_POST(self):
        if self.path != '/api/solve':
            return self.send_error(404)
        try:
            size = int(self.headers.get('Content-Length', '0'))
            if size > 4096: raise ValueError('Request too large')
            data = json.loads(self.rfile.read(size))
            delta = float(data['delta'])
            if not math.isfinite(delta) or delta < 0 or delta > 100: raise ValueError('Leash must be between 0 and 100')
            self.send_json(calculate(data.get('example', 'simple'), data['method'], delta, data.get('reference'), data.get('editable')))
        except (ValueError, KeyError, TypeError, json.JSONDecodeError) as exc:
            self.send_json({'error': str(exc)}, 400)
    def send_json(self, value, status=200):
        self.send_bytes(json.dumps(value, allow_nan=False).encode(), 'application/json', status)
    def send_bytes(self, body, kind, status=200):
        self.send_response(status); self.send_header('Content-Type', kind); self.send_header('Content-Length', str(len(body))); self.end_headers(); self.wfile.write(body)
    def log_message(self, fmt, *args):
        pass

if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--port', type=int, default=8765); args = parser.parse_args()
    print(f'Visualizer running at http://127.0.0.1:{args.port}', flush=True)
    ThreadingHTTPServer(('127.0.0.1', args.port), Handler).serve_forever()
