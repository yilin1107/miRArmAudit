"""Figure 6. Pair coverage and the sources available for other-donor ranking."""

from matplotlib.patches import FancyArrowPatch, Patch

from figures import (
    Line2D,
    ds,
    fig,
    finish,
    grid,
    ink,
    label,
    muted,
    np,
    openplot,
    rule,
    table,
    text,
    wine,
)


def fig6():
    """Transfer to new names within the same three series. Compare two coverage criteria."""
    status = table(5).status.value_counts()
    coverage = table(6)
    at10 = coverage.query("min_reads==10").set_index("series").loc[ds]
    strict = table(7).set_index("series").loc[ds]
    assert (strict.common_pairs == at10.complete_pairs).all()
    assert (strict.observations == strict.common_pairs * strict.libraries).all()
    assert strict.coverage_lost.eq(0).all()
    start = int(strict.paired_names.iloc[0])
    gaps = [
        status.excluded,
        status.short,
        status.no_precursor + status.multiple_precursors,
    ]
    levels = start - np.r_[0, np.cumsum(gaps)]
    assert (
        levels[-1] == status.accepted
        and strict.unique_precursor_panel.eq(levels[-1]).all()
    )
    assert levels.tolist() == [1020, 948, 942, 898]
    titles = [
        f"{sample} ({libs})"
        for sample, libs in zip(["Plasma", "Plasma", "Thyroid"], strict.libraries)
    ]
    f = fig(6.13)
    label(
        f,
        0.008,
        0.989,
        "A",
        "A second panel excludes the 72 original pairs",
    )
    centers = [0.118, 0.365, 0.609, 0.863]
    stages = ["Paired names", "New pairs", "Both arms ≥18 nt", "One precursor per pair"]
    for j, (x, title, total) in enumerate(zip(centers, stages, levels)):
        text(f, x, 0.909, f"{total:,}", 11, wine if j == 3 else ink, False, "center")
        text(f, x, 0.873, title, 8.5, ink, False, "center")
        if j < 3:
            mid = (x + centers[j + 1]) / 2
            f.add_artist(
                FancyArrowPatch(
                    (x + 0.045, 0.909),
                    (centers[j + 1] - 0.045, 0.909),
                    lw=0.7,
                    mutation_scale=8,
                    arrowstyle="-|>",
                    transform=f.transFigure,
                    color=muted,
                )
            )
            text(
                f,
                mid,
                0.944,
                "−" + str(gaps[j]) + [" original", " too short", " unresolved"][j],
                8.2,
                muted,
                False,
                "center",
            )

    label(f, 0.008, 0.832, "B", "Pairs with ≥10 reads per arm")
    label(f, 0.53, 0.832, "C", "Eligible pair–library observations")
    a = f.add_axes([0.144, 0.566, 0.35, 0.180])
    props = ["any_library_pairs", "at_least_80pct_pairs", "complete_pairs"]
    handles = []
    for k, (name, field, c, m) in enumerate(
        zip(
            ["≥1 library", "≥80%", "All libraries"],
            props,
            [ink, muted, wine],
            ["s", "^", "o"],
        )
    ):
        handles.append(
            Line2D(
                [],
                [],
                marker=m,
                mec=c,
                mfc=c if k == 2 else "white",
                ms=4.8,
                lw=0,
                label=name,
            )
        )
        for j, n in enumerate(ds):
            y = j * 3.5 + k
            count = int(at10.at[n, field])
            a.hlines(y, 0, count, color="#A4A1A0", lw=0.7)
            a.plot(
                count,
                y,
                marker=m,
                mec=c,
                mfc=c if k == 2 else "white",
                ms=4.8,
                zorder=3,
                clip_on=False,
            )
            a.text(count + 1.75, y, str(count), color=c, va="center", size=8.25)
    a.set(
        xlim=(0, 58),
        xticks=[0, 10, 20, 30, 40, 50],
        ylim=(9.75, -0.75),
        yticks=[1, 4.5, 8],
        yticklabels=titles,
        xlabel="Eligible pairs out of 898",
    )
    a.tick_params(axis="y", pad=6, length=0)
    for y in [2.75, 6.25]:
        a.axhline(y, color=grid, zorder=0, lw=0.55)
    a.legend(
        handles=handles,
        ncol=3,
        columnspacing=1.5,
        handlelength=1,
        handletextpad=0.35,
        bbox_to_anchor=(0.44, 1.045),
        loc="lower center",
        borderaxespad=0,
    )

    loc = table(53).query("shared=='keep'").set_index(["support", "series"])
    add = loc.loc["additional"].loc[ds]
    allobs = loc.loc["all_eligible"].loc[ds]
    full = loc.loc["complete"].loc[ds]
    assert (full.observations == strict.observations).all()
    assert (add.observations + full.observations == allobs.observations).all()
    assert (full.observations.sum(), allobs.observations.sum()) == (111, 468)
    b = f.add_axes([0.669, 0.566, 0.305, 0.180])
    for j, n in enumerate(ds):
        for k, df in enumerate([full, allobs]):
            num = int(df.at[n, "observations"])
            color = wine if k else ink
            b.barh(
                j * 2.55 + k,
                num,
                0.58,
                color=color if k else "white",
                ec=color,
                lw=0.75,
            )
            b.text(
                num + 5,
                j * 2.55 + k,
                str(num),
                ha="left",
                va="center",
                size=8.45,
                color=color,
            )
    qc=table(77).query("panel=='additional' and series=='GSE199533' and design=='exclude5'")
    after=int(qc.query("scope=='common'").eligible.iloc[0])
    assert after==36 and qc.query("scope=='local'").eligible.iloc[0]==219
    b.plot(after,2.55,marker="D",mfc="white",mec=wine,ms=4.6)
    b.text(after+9,2.55,"36 after exclusion",va="center",size=8.1,color=wine)
    b.set(
        xlim=(0, 254),
        xticks=[0, 50, 100, 150, 200],
        ylim=(6.9, -0.8),
        yticks=[0.5, 3.05, 5.6],
        yticklabels=titles,
        xlabel="Eligible observations",
    )
    b.tick_params(axis="y", length=0, pad=5)
    b.legend(
        handles=[
            Patch(facecolor="white", ec=ink, label="All libraries"),
            Patch(color=wine, label="Per library"),
        ],
        loc="lower center",
        bbox_to_anchor=(0.43, 1.045),
        handlelength=1.3,
        ncol=2,
        columnspacing=1.5,
        borderaxespad=0,
    )
    label(
        f,
        0.008,
        0.469,
        "D",
        "Which affected observations can other donors identify?",
    )
    sources = (
        table(66)
        .query("panel=='additional' and shared=='keep'")
        .set_index(["source", "series"])
    )
    unrestricted = sources.loc["all_other"].loc[ds + ["ALL"]]
    restricted = sources.loc["eligible_other"].loc[ds + ["ALL"]]
    for frame in [unrestricted, restricted]:
        assert frame.affected.tolist() == allobs.affected.tolist() + [
            int(allobs.affected.sum())
        ]
        assert (frame.rankable + frame.no_source == frame.affected).all()
        assert (frame.hits_positive == frame.hits_all_tags).all()
    assert (unrestricted.loc[ds, "hits_positive"] == allobs.heldout_top2_hit).all()
    assert (allobs.local_top1_hit == allobs.affected).all()
    assert (allobs.top2_hit == allobs.affected).all()
    assert restricted.no_source.tolist() == [2, 1, 3, 6]
    assert (
        unrestricted.at["ALL", "hits_positive"],
        restricted.at["ALL", "hits_positive"],
    ) == (64, 58)

    # Each denominator in the two ranking columns excludes unavailable sources.
    # The original coverage of the tested library is fixed in both analyses.
    columns = [
        (0.044, "Series"),
        (0.230, "Opposite /\neligible"),
        (0.373, "Affected"),
        (0.497, "Library\ntop 1"),
        (0.645, "All other\nlibraries"),
        (0.797, "Eligible\nsubset"),
        (0.939, "No eligible\nsource"),
    ]
    for i, (x, header) in enumerate(columns):
        text(f, x, 0.401, header, 8.4, muted, False, "left" if i == 0 else "center")
    rule(f, 0.044, 0.987, 0.371)
    for j, name in enumerate([*ds, "ALL"]):
        total = name == "ALL"
        obs = allobs.sum() if total else allobs.loc[name]
        both = []
        for source in [unrestricted, restricted]:
            r = source.loc[name]
            both.append(f"{int(r.hits_positive)} / {int(r.rankable)}")
        vals = [
            "Total" if total else name,
            f"{int(obs.opposite)} / {int(obs.observations)}",
            str(int(obs.affected)),
            f"{int(obs.local_top1_hit)} / {int(obs.affected)}",
            *both,
            str(int(restricted.at[name, "no_source"])),
        ]
        for i, ((x, _), val) in enumerate(zip(columns, vals)):
            emphasize = total and i >= 4
            text(
                f,
                x,
                0.349 - 0.031 * j - 0.007 * total,
                val,
                8.6,
                wine if emphasize else ink,
                total,
                "left" if i == 0 else "center",
            )
    rule(f, 0.044, 0.987, 0.27)

    label(f, 0.008, 0.204, "E", "miR-493 in GSM5974775")
    label(f, 0.542, 0.204, "F", "Additional miR-493-5p sequences")
    v = (
        table(55)
        .query("shared=='keep' and arm=='5p' and all_reads>0")
        .sort_values("length")
    )
    assert v.library.unique().tolist() == ["GSM5974775"] and v.length.tolist() == [
        19,
        20,
        21,
    ]
    c = v.iloc[0]
    ax = f.add_axes([0.175, 0.069, 0.264, 0.090])
    ax.axvline(0, color=muted, lw=0.65, ls=(0, (3, 2)))
    for j, (h, l) in enumerate(
        [(c.exact5, c.exact3), (c.pool5, c.pool3), (c.after5, c.after3)]
    ):
        n = np.log2(h / l)
        ax.hlines(j, min(0, n), max(0, n), color=muted, lw=0.7)
        ax.plot(
            n,
            j,
            marker=["s", "o", "^"][j],
            mfc=wine if j == 1 else "white",
            mec=wine if j == 1 else ink,
            ms=5.1,
        )
        ax.text(
            n + 0.155 * np.sign(n),
            j,
            f"{h}/{l}",
            ha="left" if n > 0 else "right",
            va="center",
            size=8.4,
            color=wine if j == 1 else ink,
        )
    ax.set(
        xlim=(-1.88, 1.98),
        ylim=(2.42, -0.5),
        yticks=[0, 1, 2],
        yticklabels=["Exact", "Pool", "Omit 19 nt"],
        xticks=[-1, 0, 1],
        xlabel="log₂(5p/3p)",
    )
    openplot(ax)
    xx = [0.598, 0.711, 0.834, 0.95]
    for x0, n in zip(xx, ["Length", "This library", "Other 12", "All 13"]):
        text(f, x0, 0.15, n, 8.35, muted, False, "center")
    rule(f, 0.559, 0.983, 0.132)
    for j, row in enumerate(v.itertuples()):
        for x0, h in zip(
            xx,
            [
                str(row.length) + " nt",
                row.in_library,
                row.in_other_donors,
                row.all_reads,
            ],
        ):
            text(
                f,
                x0,
                0.112 - 0.032 * j,
                str(h),
                8.65,
                wine if j == 0 else ink,
                j == 0,
                "center",
            )
    rule(f, 0.559, 0.983, 0.028)
    finish(f, "Fig6_custom")


if __name__ == "__main__":
    fig6()
