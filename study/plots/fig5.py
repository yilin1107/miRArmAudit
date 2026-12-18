"""Figure 5. Public series on shared support and matched plasma protocols."""

from figures import (
    Line2D,
    ds,
    fig,
    finish,
    grid,
    ink,
    label,
    muted,
    names,
    rule,
    rules,
    table,
    text,
    wine,
)


def fig5():
    f = fig(6.13)
    label(f, 0.008, 0.99, "A", "Pairs covered in every library")
    label(f, 0.53, 0.99, "B", "Disagreements by read cutoff")
    t = table(1).query("minimum==10 and shared=='allow'")
    x = table(1).query("first=='archive' and second=='pool' and shared=='allow'")
    a = f.add_axes([0.68, 0.730, 0.292, 0.193])
    titles = ["Plasma (30)", "Plasma (13)", "Thyroid (9)"]
    for j, n in enumerate(ds):
        q = t[t.series == n]
        u = dict(zip(q["first"], q.n_first)) | dict(zip(q["second"], q.n_second))
        vals = [u[r] for r in rules] + [q.common_all.iloc[0]]
        ax = f.add_axes([0.137 + j * 0.128, 0.730, 0.106, 0.193])
        ax.barh(range(5), vals, height=0.35, color=[ink, ink, ink, ink, wine])
        for i, v in enumerate(vals):
            ax.text(v + 2, i, str(int(v)), ha="left", va="center", size=8.15)
        ax.set(
            yticks=range(5),
            yticklabels=names + ["All four"] if j == 0 else [],
            xlim=(0, 51),
            xticks=[0, 20, 40],
            ylim=(4.5, -0.5),
        )
        ax.tick_params(axis="y", length=0, pad=4)
        ax.tick_params(axis="x", labelsize=8, pad=2)
        ax.set_title(titles[j], fontsize=8.45, pad=4)
        ax.axhline(3.5, color=grid, lw=0.5)
        if j == 1:
            ax.set_xlabel("Eligible pairs out of 72", labelpad=3)
        z = x[x.series == n].set_index("minimum").loc[[1, 10, 25]]
        for i, r in enumerate(z.itertuples()):
            perc = 100 * r.opposite / r.observations
            y = j * 3.15 + i
            a.hlines(y, 0, perc, lw=0.7, color="#A39D9E")
            a.plot(
                perc,
                y,
                marker=["s", "o", "^"][i],
                mfc=wine if i == 1 else "white",
                mec=wine if i == 1 else ink,
                ms=4.6,
                clip_on=False,
                zorder=3,
            )
            a.text(perc + 1.6, y, f"{r.opposite}/{r.observations}", va="center", size=8)
        if j < 2:
            a.axhline(j * 3.15 + 2.575, c=grid, lw=0.55)
    a.xaxis.labelpad = 2
    a.set(
        yticks=[1, 4.15, 7.3],
        yticklabels=titles,
        xlim=(0, 46),
        xticks=[0, 10, 20, 30, 40],
        ylim=(8.80, -0.50),
        xlabel="Opposite dominant arms (%)",
    )
    a.tick_params(axis="y", length=0, pad=4)
    a.legend(
        handles=[
            Line2D([], [], lw=0, mfc=c, mec=h, marker=k, label=v, ms=4.8)
            for k, c, h, v in [
                ("s", "white", ink, "≥1"),
                ("o", wine, wine, "≥10"),
                ("^", "white", ink, "≥25"),
            ]
        ],
        bbox_to_anchor=(0.48, 1.01),
        loc="lower center",
        ncol=3,
        handlelength=1,
        handletextpad=0.3,
        columnspacing=1.5,
        borderaxespad=0,
    )

    examples(f)
    protocols(f)
    label(f, 0.008, 0.293, "E", "Recovery by screening strategy")
    z = table(49).query("panel=='original'").set_index("screen")
    order = ["study_top1", "study_top2", "per_library_top1", "all"]
    assert z.loc[order, "affected_cells"].tolist() == [95, 99, 99, 99]
    assert z.loc[order, "trials_with_detected_event"].tolist() == [25, 39, 30, 50]
    for j, (x, k, title) in enumerate(
        [
            (0.151, "affected_cells", "Observations"),
            (0.350, "trials_with_detected_event", "Omissions"),
        ]
    ):
        a = f.add_axes([x, 0.060, 0.177, 0.153])
        a.set(xlim=(0, 167), ylim=(3.5, -0.5))
        a.axis("off")
        text(f, x + 0.062, 0.234, title, 8.45, muted, False, "center")
        total = z.at["all", k]
        for r, (name, tag) in enumerate(
            zip(order, ["Study top 1", "Study top 2", "Library top 1", "Full scan"])
        ):
            num = z.at[name, k]
            y = 0.060 + 0.153 * (3.5 - r) / 4
            c = wine if r == 2 else ink
            if j == 0:
                text(f, x - 0.012, y, tag, 8.55, c, False, "right")
            a.barh(r, 100 * num / total, 0.43, color=c)
            a.text(105, r, f"{num}/{total}", size=8.35, va="center", color=c)
        a.plot([0, 100], [3.58, 3.58], color=muted, lw=0.55, clip_on=False)
        for xx, lab in [(0, "0"), (100, "100%")]:
            a.text(xx, 3.88, lab, va="top", ha="center", size=7.9, color=muted)
    label(f, .546, .293, "F", "Local coverage reveals miR-144")
    z=table(78).iloc[0]
    a=f.add_axes([.733,.091,.231,.119])
    a.axvline(0,color=muted,lw=.7)
    a.set(xlim=(-2.2,1.3),ylim=(-.55,2.55),yticks=[2,1,0],yticklabels=["Archive","Pool","Omit rank 3"],xticks=[-2,-1,0,1],xlabel="log₂(5p/3p) in GSM3318927")
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y",length=0)
    for i,v in enumerate([z.exact,z.pool,z.after]):
        y=2-i
        c=wine if i==2 else ink
        a.hlines(y,0,v,color=c,lw=1.1)
        a.plot(v,y,"o" if i else "s",ms=4.3,mec=c,mfc=c if i else 'white')
        a.text(v+.17 if i!=2 else v-.16,y,f"{v:+.3f}".replace("-","−"),size=8.3,va="center",ha="left" if i!=2 else "right",color=c,bbox=dict(facecolor="white",edgecolor="none",pad=.55))
    text(f,.76,.232,"20-nt 5p insert, 124 reads",8.4,muted,False,"center")
    finish(f, "Fig5_public")


def examples(f):
    label(f,.008,.653,"C","Excluding plasma library 5")
    z=table(77).query("panel=='original' and scope=='common'")
    for x,col in zip([.035,.277,.365],["All series","Original","Filtered"]):
        text(f,x,.596,col,8.3,muted,False,"left" if x==.035 else "center")
    rule(f,.032,.40,.576)
    for i,lab in enumerate(["Eligible observations","Opposite signs","Flagged by local top 1","Omissions identified"]):
        text(f,.034,.547-i*.047,lab,8.35)
    for x,design,c in [(.277,'deposited',ink),(.365,'exclude5',wine)]:
        u=z.loc[(z.series!='GSE199533') | (z.design==design)].sum(numeric_only=True)
        for i,n in enumerate([int(u.eligible),int(u.opposite),f"{int(u.local_affected)}/{int(u.affected)}",f"{int(u.top1local)}/{int(u.influential)}"]):
            text(f,x,.547-i*.047,str(n),8.55,c,x>.3,"center")
    rule(f,.032,.40,.373)
    text(f,.217,.340,"Common coverage within each series",8.12,muted,False,"center")


def protocols(f):
    """One point per library. Offset only the vertical position of close points."""
    label(f, 0.416, 0.653, "D", "let-7d across five protocols, log₂(5p/3p)")
    plasma = table(60).query("pair=='hsa-let-7d'")
    summary = table(62).query("pair=='hsa-let-7d' and scope=='all_5'").set_index("rule")
    studies = list(plasma.groupby(["donor", "visit"], sort=True))
    assert len(studies) == 6 and all(
        len(t) == t.protocol.nunique() == 5 for _, t in studies
    )
    assert summary.opposite_to_archive.tolist() == [0, 11, 3]
    assert summary.visits_opposite.tolist() == [6, 1, 6]
    cols = [
        ("archive", "archive_log2", "Archive"),
        ("pool", "pool_log2", "Pool"),
        ("pool_without_20nt", "omitted_log2", "Omit 20 nt"),
    ]
    text(f, 0.502, 0.601, "Draw", 8.15, muted, False, "center")
    for row, what in enumerate(["Opposite to archive", "Mixed draws", "Median range"]):
        text(f, 0.429, 0.373 - row * 0.026, what, 8.05, muted)
    rule(f, 0.429, 0.985, 0.389)
    for i, (kind, key, name) in enumerate(cols):
        center = 0.588 + 0.158 * i
        width = 0.143
        c = wine if i == 2 else ink
        a = f.add_axes([center - width / 2, 0.43, width, 0.152])
        a.set(xlim=(-2.5, 3.7), ylim=(5.5, -0.5), xticks=[-2, 0, 2])
        a.tick_params(axis="both", length=0, pad=2.0, labelsize=8)
        a.set_yticks(range(6), [f"{d}{v}" for (d, v), _ in studies] if i == 0 else [])
        a.spines["left"].set_visible(False)
        a.axvline(0, lw=0.62, color=ink, zorder=0)
        for boundary in (1.5, 3.5):
            a.axhline(boundary, color=grid, lw=0.42, zorder=0)
        text(f, center, 0.601, name, 8.3, c, False, "center")
        for j, (_, draw) in enumerate(studies):
            vals = sorted(draw[key])
            a.hlines(j, vals[0], vals[-1], lw=0.8, color=muted, zorder=1)
            # Preserve the exact x value even for a tie or near-zero point.
            shown = []
            for x in vals:
                offset = next(
                    d
                    for d in (0, -0.30, 0.30)
                    if all(abs(x - u) > 0.27 or d != v for u, v in shown)
                )
                shown.append((x, offset))
                a.scatter(x, j + offset, s=9, ec="white", fc=c, lw=0.35, zorder=3)
        r = summary.loc[kind]
        lab = [
            "—" if i == 0 else f"{int(r.opposite_to_archive)}/{int(r.libraries)}",
            f"{int(r.visits_opposite)}/{int(r.donor_visits)}",
            f"{r.median_spread:.2f}",
        ]
        for row, value in enumerate(lab):
            text(
                f,
                center,
                0.373 - row * 0.026,
                value,
                8.2,
                c,
                i == 2 and row < 2,
                "center",
            )


if __name__ == "__main__":
    fig5()
