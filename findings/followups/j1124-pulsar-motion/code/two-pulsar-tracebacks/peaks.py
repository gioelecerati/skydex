from model import *


def scan(mode):
    name = "J1809-2332"
    target, t, e = load_pulsar("pulsar_targets.csv", name)
    if mode in [1, 2, 4]:
        target.update(pmra=12.0, pmdec=-6.0, pmra_error=3.0, pmdec_error=3.0)
    cat = StarCatalog("restored1809.csv", "Av_profile_" + name + ".txt")
    if mode in [3, 4]:
        cat.df = cat.df.sort_values("source_id").reset_index(drop=True)
    s = cat.apply_filters(1)
    sim = KinematicSimulator(
        target, dict(mean=t, error=e, min=t - e, max=t + e), dict(N=1000, sigma=3)
    )
    hits = pd.read_csv(
        "sim1809_1_%d.csv" % mode, index_col="row", dtype={"source_id": str}
    )
    assert (s.source_id == hits.source_id).all()
    hits = s.join(hits.drop(columns="source_id"))
    ids = Path("fig4ids.txt").read_text().split()
    test = hits[(hits.crossing_probability > 0) | hits.source_id.isin(ids)].copy()
    print(mode, len(test), flush=True)
    with open(os.devnull, "w") as quiet, contextlib.redirect_stdout(quiet):
        results, d = sim.run_time_series(test, np.arange(t - e, t + e, 100), len(test))
    results = results[
        ["source_id", "peak_probability", "kinematic_age", "crossing_probability"]
    ].copy()
    results["at67900"] = results.source_id.map(lambda i: d[i][49])
    results.to_csv("peaks%d.csv" % mode, index_label="row")
    print(
        mode,
        "peak",
        results[results.crossing_probability > 0].head(3).to_string(),
        "Fig4",
        results[results.source_id.isin(ids)].to_string(),
        flush=True,
    )


if __name__ == "__main__":
    scan(int(sys.argv[1]))
