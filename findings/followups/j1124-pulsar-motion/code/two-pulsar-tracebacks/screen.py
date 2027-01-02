from paths import *
from multiprocessing import Pool
from pathlib import Path
import sys, time


def chunk(arg):
    pid, s, pow2, seed = arg
    center, (age, dt), (d, sd), pr, pms = P[pid]
    z = normal(pow2, seed)
    X, V = star(s, center, z)
    t = np.maximum(0, age + dt * z[9])
    return np.array(
        [
            score(X, V, z, t, pm, d, sd, rot).mean(axis=1)
            for pm in pms
            for rot in range(4)
        ]
    ).T


def run(pid, pow2, seed):
    fn = "cone%d.csv" % pid
    s = pd.read_csv(fn).sort_values("source_id").reset_index(drop=True)
    assert s.source_id.is_unique and s.parallax_over_error.min() > 5
    a = nominal(s, pid)
    print(
        "pid",
        pid,
        len(s),
        a.theta.max(),
        np.sum(a.theta <= 0.5),
        np.sum(a.theta <= 0.6177),
        np.sum(a.theta <= 0.75),
        flush=True,
    )
    print("nulls", s.isna().sum().to_dict(), flush=True)
    step = 2 ** (17 - pow2)
    with Pool(4) as pool:
        start = time.time()
        out = []
        for i, q in enumerate(
            pool.imap(
                chunk,
                (
                    (pid, s.iloc[j : j + step], pow2, seed + j)
                    for j in range(0, len(s), step)
                ),
            )
        ):
            out.append(q)
            if i % 100 == 0:
                print(i, round(time.time() - start, 1), flush=True)
    a[[f"{m}{rot*90}" for m in ["old", "new"] for rot in range(4)]] = np.vstack(out)
    assert a.notna().all().all()
    a.to_csv("scores%d_%d.csv" % (pid, seed), index=False)


if __name__ == "__main__":
    run(*map(int, sys.argv[1:]))
