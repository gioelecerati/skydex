from paths import *
import sys


def main():
    rows = []
    draws = []
    geo = []
    for i, p in enumerate([1809, 1124]):
        s = pd.read_csv("pair.csv").iloc[[i]]
        center, (age, dt), (d, sd), plx, pms = P[p]
        precise = [
            (
                15 * (18 + 9 / 60 + 50.243 / 3600)
                + 1.5 * 12.0 / 3.6e6 / np.cos(np.deg2rad(23.54)),
                -23 - 32 / 60 - 22.72 / 3600 - 1.5 * 6 / 3.6e6,
            ),
            (171.16325, -59.272091),
        ][i]
        for cname, c in [("Table1", center), ("precise", precise)]:
            X, V = star(s, c, np.zeros((10, 1)))
            for t in ([67.9, 68.0, 63.0, 73.0] if not i else [2.0]):
                q = (X - V * t)[:, 0, 0]
                for m, pm in zip(["old", "new"], pms):
                    h = np.array([1, -AS * pm[0] * t, -AS * pm[1] * t])
                    sep = np.arctan2(np.linalg.norm(np.cross(h, q)), np.dot(q, h))
                    geo.append(
                        [
                            p,
                            cname,
                            t,
                            m,
                            -t * pm[0],
                            -t * pm[1],
                            sep / AS,
                            d * sep,
                            np.linalg.norm(q - d * h),
                        ]
                    )
        for rep in range(6):
            z = normal(16, 11241 + rep)
            for cname, c in [("Table1", center), ("precise", precise)]:
                X, V = star(s, c, z)
                for model, d0, sig in [("d", d, sd), ("plx", *plx)] + (
                    [("near", 600, 180)] if not i else []
                ):
                    for m, pm in [("old", pms[0]), ("new", pms[1])] + (
                        [("means-only", (12, -6, 2.2, 4.5))] if not i else []
                    ):
                        for time in (
                            ["age_draw", age, 67.9] if not i else ["age_draw", age]
                        ):
                            t = (
                                np.maximum(0, age + dt * z[9])
                                if time == "age_draw"
                                else time
                            )
                            a = score(X, V, z, t, pm, d0, sig, 0, model).mean()
                            rows.append([p, cname, model, m, str(time), rep, a])
            if not i:
                X, V = star(s, center, z)
                for t in np.arange(630, 731) * 0.1:
                    for m, pm in zip(["old", "new"], pms):
                        a = score(X, V, z, t, pm, d, sd).mean()
                        draws.append([t, m, rep, a])
    a = pd.DataFrame(rows, columns="pulsar center model motion age replicate p".split())
    aa = a.groupby(list(a.columns[:5])).p.agg(["mean", "sem"]).reset_index()
    aa.to_csv("focus.csv", index=False)
    pd.DataFrame(
        geo,
        columns="pulsar center kyr motion east_arcsec north_arcsec separation_arcsec projected_at_pulsar_pc nominal_3D_pc".split(),
    ).to_csv("geometry.csv", index=False)
    pd.DataFrame(draws, columns=["kyr", "motion", "rep", "p"]).groupby(
        ["kyr", "motion"]
    ).p.agg(["mean", "sem"]).reset_index().to_csv("scan.csv", index=False)


if __name__ == "__main__":
    main()
