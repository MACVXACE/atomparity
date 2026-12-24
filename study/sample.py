"""Draw the study sample described in PROTOCOL.md: sample.py POPULATION_JSON OUTPUT."""

import json
import random
import sys

PROBE = set(
    "1ejg 4udf 1a02 3nir 1igy 4hhb 1l2y 2lzm 1ubq 7bv2 6lu7 1cbn 5e1n 1vii 1d3z 1fsd 2igd 1h3o "
    "1hsg 3k0n".upper().split()
)

with open(sys.argv[1]) as handle:
    hits = json.load(handle)["result_set"]
ids = sorted({hit["identifier"] if isinstance(hit, dict) else hit for hit in hits} - PROBE)
chosen = random.Random(20261225).sample(ids, 1000)
with open(sys.argv[2], "w") as handle:
    handle.write("\n".join(chosen) + "\n")
print(f"population {len(ids)}, sampled {len(chosen)}")
