"""Extract the relevant fields from an official ATNF package already downloaded to atnf.tar.gz."""

import tarfile, hashlib, re
from pathlib import Path

f = Path("atnf.tar.gz")
print(hashlib.sha256(f.read_bytes()).hexdigest())
with tarfile.open(f) as t:
    s = t.extractfile("psrcat_tar/psrcat.db").read().decode("latin1")
    print(s.splitlines()[0])
    for block in s.split("@-----"):
        if re.search("^PSRJ +J(1809-2332|1124-5916) ", block, re.M):
            print(
                "\n".join(
                    l
                    for l in block.splitlines()
                    if l.split(" ")[0]
                    in ("PSRJ", "PMRA", "PMDEC", "DIST_A", "DIST_AMN", "DIST_AMX")
                )
            )
