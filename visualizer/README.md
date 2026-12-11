# Fréchet Edit Lab

This local interface runs the actual Python solvers and records their DP cell updates. From the repository root:

```sh
python -m pip install -e .
python visualizer/server.py
```

Open http://127.0.0.1:8765. Use `--port 8766` to change the port. The server listens only on localhost. Each replay is a recorded execution, not a second JavaScript implementation. Timings include tracing and are not benchmarks.
