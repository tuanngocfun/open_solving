import concurrent.futures
import subprocess
import sys
import threading
import time
from pathlib import Path

targets_file = sys.argv[1] if len(sys.argv) > 1 else "targets_4m_5m_all.txt"
out_path = Path(sys.argv[2] if len(sys.argv) > 2 else "gcds_4m_5m_all.txt")
workers = int(sys.argv[3]) if len(sys.argv) > 3 else 2

targets = [int(x.strip()) for x in Path(targets_file).read_text().splitlines() if x.strip()]

# Load existing checkpoint
done = {}
if out_path.exists():
    for line in out_path.read_text().splitlines():
        parts = line.strip().split()
        if len(parts) == 2:
            try:
                done[int(parts[0])] = parts[1]
            except ValueError:
                pass

todo = [t for t in targets if t not in done]
print(f"Total targets: {len(targets)}, already done: {len(done)}, todo: {len(todo)}", flush=True)

if not todo:
    ordered = [f"{t} {done[t]}" for t in targets]
    out_path.write_text("\n".join(ordered) + "\n")
    sys.exit(0)

lock = threading.Lock()
f_out = open(out_path, "a", buffering=1)
t0 = time.time()
completed = 0

chunks = [todo[i::workers] for i in range(workers)]

def run_chunk(lines):
    global completed
    if not lines:
        return
    proc = subprocess.Popen(
        ["./gcd_fast_even"],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        bufsize=1,
    )
    assert_err = []
    def feed():
        for t in lines:
            proc.stdin.write(f"{t}\n")
        proc.stdin.close()
    th = threading.Thread(target=feed, daemon=True)
    th.start()
    for line in proc.stdout:
        line = line.strip()
        if not line:
            continue
        l_s, h_s = line.split()
        L = int(l_s)
        with lock:
            if L not in done:
                done[L] = h_s
                f_out.write(f"{L} {h_s}\n")
                f_out.flush()
                completed += 1
                if completed % 25 == 0 or completed == len(todo):
                    el = time.time() - t0
                    rate = completed / el if el > 0 else 0.0
                    eta = (len(todo) - completed) / rate if rate > 0 else 0.0
                    print(f"Progress: {len(done)}/{len(targets)} (+{completed} in {el:.1f}s, {rate:.2f}/s, ETA {eta:.0f}s)", flush=True)
    proc.wait()
    th.join()
    if proc.returncode != 0:
        err = proc.stderr.read()
        raise RuntimeError(f"gcd_fast_even failed rc={proc.returncode}: {err}")

try:
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        list(ex.map(run_chunk, chunks))
finally:
    f_out.close()

# Reorder canonically once complete
ordered = [f"{t} {done[t]}" for t in targets]
tmp = out_path.with_suffix(".tmp")
tmp.write_text("\n".join(ordered) + "\n")
tmp.replace(out_path)
print(f"COMPLETE: {len(ordered)} targets in {time.time()-t0:.1f}s -> {out_path}", flush=True)
