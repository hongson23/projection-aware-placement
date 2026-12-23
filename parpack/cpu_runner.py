"""Runs a TRIAL of the builder on CPU (only to check that the E7-mini code/spec is feasible; the timings/results are NOT used in the paper).
  CUDA_VISIBLE_DEVICES= nice -n 19 taskset -c 24-31 python bo_dung_chung/e7mini/cpu_runner.py <builder file> <builder args...>
Replaces DEV = "cuda" → "cpu" in memory (the file is not modified) and turns torch.cuda.* functions into no-ops/CPU equivalents.
"""
import sys, torch
torch.cuda.synchronize = lambda *a, **k: None
torch.cuda.get_rng_state = lambda *a, **k: torch.get_rng_state()
torch.cuda.set_rng_state = lambda *a, **k: None
torch.cuda.current_device = lambda *a, **k: 0
torch.cuda.max_memory_allocated = lambda *a, **k: 0
torch.cuda.set_per_process_memory_fraction = lambda *a, **k: None
_fork = torch.random.fork_rng
torch.random.fork_rng = lambda devices=None, **k: _fork(devices=[], **k)
f = sys.argv[1]; src = open(f, encoding="utf-8").read()
assert src.count('DEV = "cuda"') == 1; src = src.replace('DEV = "cuda"', 'DEV = "cpu"')
sys.argv = [f] + sys.argv[2:]
exec(compile(src, f, "exec"), {"__name__": "__main__", "__file__": f})
