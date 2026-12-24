import concurrent.futures
import os
import subprocess
import time
from pathlib import Path

targets = [x.strip() for x in Path("targets_1m_2m_ge95.txt").read_text().splitlines() if x.strip()]
n = len(targets)
workers = min(4, os.cpu_count() or 1)
chunks = [targets[i::workers] for i in range(workers)]

def run_chunk(lines):
    proc = subprocess.run(
        ["./gcd_batch"],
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
Path("gcds_1m_2m_ge95.txt").write_text("\n".join(ordered) + "\n")
print(f"Computed {len(ordered)} exact GMP G_L values using {workers} workers in {time.time() - t0:.2f}s")
