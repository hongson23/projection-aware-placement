"""chay_cpu_thu.py (13/12/2026) — DRY RUN on CPU of one builder placement step (only to check that the VM spec loads and that initialization and
the penalty function run with partition walls). NOT for results: the builder file is not modified; the source is loaded, DEV = "cuda" → "cpu" is replaced in memory,
and torch.cuda.* calls (synchronize, RNG state, memory) are replaced by CPU equivalents. The budget is set by the call (very small).
Usage: python cpu_dry_run.py <builder file> <builder arguments...>"""
import sys, torch
torch.cuda.synchronize = lambda *a, **k: None
torch.cuda.get_rng_state = lambda *a, **k: torch.get_rng_state()
torch.cuda.set_rng_state = lambda *a, **k: None
torch.cuda.current_device = lambda: 0
torch.cuda.max_memory_allocated = lambda *a, **k: 0
torch.cuda.device_count = lambda: 1
f = sys.argv[1]; src = open(f).read()
assert src.count('DEV = "cuda"') == 1
src = src.replace('DEV = "cuda"', 'DEV = "cpu"')
sys.argv = [f] + sys.argv[2:]
exec(compile(src, f, "exec"), {"__name__": "__main__", "__file__": f})
