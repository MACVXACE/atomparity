"""Run one reader over one shard of the cached sample: run.py READER FORMAT SHARD/SHARDS.

Appends one JSON line per file and skips files already done, so it can be stopped and resumed.
"""

import gzip
import json
import signal
import sys
import tempfile
import time
from pathlib import Path

from atomparity.compare import judge
from atomparity.readers import run, version
from atomparity.truth import read

HERE = Path(__file__).parent


def expire(*_: object) -> None:
    raise TimeoutError("no answer after 60 s")


def main() -> None:
    reader, fmt, shard = sys.argv[1:]
    index, count = map(int, shard.split("/"))
    ids = (HERE / "sample.txt").read_text().split()[index::count]
    out = HERE / "cache" / f"{reader}.{fmt}.{index}of{count}.jsonl"
    done = {json.loads(s)["id"] for s in out.read_text().splitlines()} if out.exists() else set()
    signal.signal(signal.SIGALRM, expire)
    with out.open("a") as sink, tempfile.TemporaryDirectory() as folder:
        for entry in ids:
            source = HERE / "cache" / f"{entry}.{fmt}.gz"
            if entry in done or not source.exists():
                continue
            plain = Path(folder, f"{entry}.{fmt}")
            plain.write_bytes(gzip.decompress(source.read_bytes()))
            record = {"id": entry, "reader": reader, "version": version(reader), "format": fmt}
            start = time.perf_counter()
            signal.alarm(60)
            try:
                output = run(reader, str(plain))
                signal.alarm(0)
                record["seconds"] = round(time.perf_counter() - start, 3)
                verdict = judge(read(plain), output.coords)
                record |= {"error": None, "chains": output.chains, **verdict.to_dict()}
            except Exception as error:
                signal.alarm(0)
                record["error"] = f"{type(error).__name__}: {error}"[:300]
            plain.unlink()
            sink.write(json.dumps(record) + "\n")
            sink.flush()


main()
