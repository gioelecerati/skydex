import requests, time, hashlib, sys, pathlib, json
from gaia import ids, cols

P = pathlib.Path
url = "https://gea.esac.esa.int/tap-server/tap/async"
ses = requests.Session()
ses.headers.update({"User-Agent": "SkydexPulsarAudit/1.0 (public Gaia data)"})


def job(name, sql):
    print(name, sql, flush=True)
    f = P(name + ".csv")
    if f.exists():
        return
    j = P(name + ".job")
    if not j.exists():
        P(name + ".adql").write_text(sql)
        r = ses.post(
            url,
            data=dict(
                REQUEST="doQuery",
                LANG="ADQL",
                FORMAT="csv",
                MAXREC=1500000,
                QUERY=sql,
                PHASE="RUN",
            ),
            timeout=90,
            allow_redirects=False,
        )
        print(r.status_code, r.headers.get("Location"), r.text[:155], flush=True)
        if not r.status_code in [303, 302]:
            r.raise_for_status()
            sys.exit(1)
        j.write_text(r.headers["Location"])
    job = j.read_text().strip()
    for i in range(45):
        time.sleep(2 if i < 3 else 12)
        r = ses.get(job + "/phase", timeout=60)
        print(name, r.status_code, r.text[:50], flush=True)
        r.raise_for_status()
        if r.text.strip() == "COMPLETED":
            break
        if r.text.strip() in ["ERROR", "ABORTED"]:
            time.sleep(1.1)
            print(ses.get(job + "/error", timeout=60).text[:1400])
            sys.exit(2)
        if r.text.strip() == "PENDING":
            time.sleep(1.1)
            ses.post(job + "/phase", data={"PHASE": "RUN"}, timeout=60)
    else:
        return
    time.sleep(1.2)
    r = ses.get(job + "/results/result", timeout=380)
    r.raise_for_status()
    print(name, len(r.content), r.content[:400], flush=True)
    assert "csv" in r.headers.get("Content-Type", "")
    f.write_bytes(r.content)
    with open("receipts.jsonl", "a") as g:
        g.write(
            json.dumps(
                dict(
                    name=name,
                    sql=sql,
                    date=time.strftime("%F %T", time.gmtime()),
                    sha=hashlib.sha256(r.content).hexdigest(),
                    n=r.content.count(b"\n") - 1,
                )
            )
            + "\n"
        )
    time.sleep(1.2)
    print(ses.delete(job, timeout=40, allow_redirects=False).status_code, flush=True)
    time.sleep(1.2)
