import concurrent.futures
import subprocess
import sys
import time
from pathlib import Path

targets_file = sys.argv[1] if len(sys.argv) > 1 else "targets_4m_5m_all.txt"
out_path = Path(sys.argv[2] if len(sys.argv) > 2 else "gcds_4m_5m_all.txt")
workers = 2

targets = [x.strip() for x in Path(targets_file).read_text().splitlines() if x.strip()]
chunks = [targets[i::workers] for i in range(workers)]

def run_chunk(lines):
    proc = subprocess.run(
        ["./gcd_fast_even"],
        input="\n".join(lines) + "\n",
        text=True,
        capture_output=True,
        check=True,
    )
    return proc.stdout.splitlines()

t0 = time.time()
out_map = {}
with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
    for res_lines in ex.map(run_chunk, chunks):
        for line in res_lines:
            l_s, h_s = line.split()
            out_map[int(l_s)] = h_s

ordered = [f"{int(t)} {out_map[int(t)]}" for t in targets]
out_path.write_text("\n".join(ordered) + "\n")
print(f"Done: {len(ordered)} targets in {time.time()-t0:.2f}s -> {out_path}")
