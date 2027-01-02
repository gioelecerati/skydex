import pandas as pd, numpy as np
from pathlib import Path

rows = []
tops = []
counts = []
for p in [1809, 1124]:
    fn = Path("scores%d_354.csv" % p)
    if not fn.exists():
        continue
    x = pd.read_csv(fn)
    if Path("scores%d_19271.csv" % p).exists():
        y = pd.read_csv("scores%d_19271.csv" % p)
        assert (x.source_id == y.source_id).all()
        x.iloc[:, 6:] = (x.iloc[:, 6:] + y.iloc[:, 6:]) / 2
    a = x.merge(pd.read_csv("photo%d.csv" % p), on="source_id", validate="1:1")

    def mask(e):
        return (a.MG_obs - 2.74 * e < 5) & (a.bp_rp - 1.34 * e < 1)

    for r in [0.5, 0.75, 1.0]:
        for model, cut in [
            ("all", a.theta > 0),
            ("wang", mask(a.ebv)),
            ("dust80", mask(0.8 * a.ebv)),
            ("dust120", mask(1.2 * a.ebv)),
            ("raw", mask(0)),
            ("brightblue", (a.MG < 1) & (a.color < 0)),
        ]:
            b = a[cut & (a.theta <= r)]
            for m in ["old", "new"]:
                for rot in [0, 90, 180, 270]:
                    c = m + str(rot)
                    t = b[c]
                    idx = b[c].idxmax()
                    rows.append(
                        [
                            p,
                            r,
                            model,
                            len(b),
                            m,
                            rot,
                            int((t >= 0.001).sum()),
                            t.sum(),
                            t.max(),
                            b.source_id.at[idx],
                        ]
                    )
                    if r == 1 and model == "wang" and rot == 0:
                        tt = b.nlargest(6, c).copy()
                        tt["field"] = p
                        tt["motion"] = m
                        tops.append(tt)
            counts.append(
                [
                    p,
                    r,
                    model,
                    len(b),
                    sum((b.old0 >= 0.001) & (b.new0 >= 0.001)),
                    sum((b.old0 >= 0.001) & (b.new0 < 0.001)),
                    sum((b.old0 < 0.001) & (b.new0 >= 0.001)),
                    sum((b.old_proj <= 10) & (b.new_proj <= 10)),
                    sum((b.old_proj <= 10) & (b.new_proj > 10)),
                    sum((b.old_proj > 10) & (b.new_proj <= 10)),
                ]
            )
    q = a[a.source_id.isin(pd.read_csv("pair.csv").source_id)]
    print(q.to_string(index=False))
    print("in candidate radius", len(a[a.theta <= q.theta.iloc[0]]))
out = pd.DataFrame(
    rows,
    columns="field radius selection n motion rotation above_0p1pct sum_p max_p top_id".split(),
)
print(
    out[(out.radius == 1) & (out.selection.isin(["wang", "brightblue"]))].to_string(
        index=False
    )
)
out.to_csv("summary.csv", index=False)
pd.concat(tops).to_csv("examples.csv", index=False)
g = pd.DataFrame(
    counts,
    columns="field radius selection n both lose gain proj_both proj_lose proj_gain".split(),
)
g.to_csv("turnover.csv", index=False)
print(g[g.selection == "wang"].to_string(index=False))
