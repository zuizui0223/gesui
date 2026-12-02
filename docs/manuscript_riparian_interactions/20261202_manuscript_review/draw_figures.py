"""Draw the manuscript and supplementary figures from the saved aggregate estimates."""
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd

HERE = Path(__file__).resolve().parent
data = pd.read_csv(HERE / "figure_estimates.csv")
available = {f.name for f in font_manager.fontManager.ttflist}
for name in ("Meiryo", "Yu Gothic", "Noto Sans CJK JP", "Hiragino Sans", "IPAexGothic"):
    if name in available:
        break
else:
    raise RuntimeError("Install a Japanese font such as Noto Sans CJK JP.")
mpl.rcParams.update({"font.family": [name, "DejaVu Sans"], "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.spines.left": False, "axes.edgecolor": "#89969a"})
INK, WATER, PLANT, EARTH = "#233740", "#16697c", "#34734c", "#995435"

def canvas():
    return plt.figure(figsize=(12.1, 4.5), facecolor="white")

def panel(fig, x, title, subtitle):
    fig.text(x, .94, title, color=INK, size=14, weight="bold", va="top")
    fig.text(x, .845, subtitle, color="#53666d", size=9.5, va="top")

def axis(fig, rect, xlim, xlabel):
    ax = fig.add_axes(rect)
    ax.set_xlim(*xlim)
    ax.set_xlabel(xlabel, labelpad=8)
    ax.grid(axis="x", color="#e2e8e7", lw=.85)
    ax.axvline(0, color="#7c898d", lw=1)
    ax.tick_params(axis="y", length=0, pad=7, colors=INK)
    ax.tick_params(axis="x", length=3, labelsize=9)
    return ax

def interval(ax, row, y, c, marker="o"):
    ax.hlines(y, row.low, row.high, color=c, lw=2)
    ax.plot(row.estimate, y, marker=marker, color=c, ms=6, zorder=3)

def save(fig, file):
    fig.savefig(HERE / file, dpi=200, facecolor="white")
    plt.close(fig)

def draw_basins():
    fig = canvas()
    panel(fig, .025, "A   別の親流域での予測", "205小流域・81親流域。各行で説明変数を追加した。")
    panel(fig, .555, "B   同じ流域に記録された生物群の対応", "国・評価法・期間、景観、記録努力、下水指標を調整。")
    ax = axis(fig, [.22,.20,.29,.54], (-13,45), "予測誤差の減少率（%）")
    vals = data[data.panel=="S1A"]
    positions = [6,5,4,3,1,0]
    for i, (y, r) in enumerate(zip(positions, vals.itertuples())):
        interval(ax,r,y, WATER if i<4 else PLANT)
    ax.set(yticks=positions, yticklabels=["底生動物の生態状態","植物相の立地嗜好","チョウの食草（目録Ⅰ）","チョウの食草（目録Ⅱ）","チョウの食草（目録Ⅰ）","チョウの食草（目録Ⅱ）"], ylim=(-.65,6.7), xticks=[-10,0,10,20,30,40])
    ax.axhline(2, color="#dde3e3", ls="--", lw=.9)
    ax = axis(fig, [.735,.20,.235,.54],(-.21,1), "流域間の調整済み相関係数")
    labels=["底生動物 × 植物相","底生動物 × チョウ","植物相 × チョウ"]
    pairs=["stress / Plant_N_incidence","stress / primary_incidence_mean","Plant_N_incidence / primary_incidence_mean"]
    for idx, key in enumerate(pairs):
        base=2-idx
        for g, off, c, m in [('all_between_H7',.12,WATER,'o'),('outside_FR_between_H7',-.12,EARTH,'s')]:
            r=data[(data.panel=='S1B')&(data.label==key)&(data.group==g)].iloc[0]
            interval(ax,r,base+off,c,m)
    ax.set(yticks=[2,1,0],yticklabels=labels,ylim=(-.55,2.55),xticks=[0,.25,.5,.75,1])
    legends=[(.04,[(WATER,'o','下水指標を追加'),(PLANT,'o','食草属を除いた植物相を追加')]),
             (.57,[(WATER,'o','欧州232小流域'),(EARTH,'s','フランスを除く80小流域')])]
    for x, items in legends:
        handles=[Line2D([],[],color=c,marker=m,lw=1.5,label=l) for c,m,l in items]
        fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(x,.008),frameon=False,ncol=2,fontsize=9)
    save(fig,"fig1_catchments.png")

def draw_families():
    fig=canvas()
    panel(fig,.025,"A   5科それぞれの食草構成", "下水指標を加えたときの親流域外予測。括弧内は流域×期間数。")
    panel(fig,.50,"B   シジミチョウ科の種別寄与", "同じ454流域×期間で、科内の傾きへの寄与が絶対値で大きい6種。")
    ax=axis(fig,[.17,.20,.28,.55],(-10,26),"予測誤差の減少率（%）")
    labels={'Hesperiidae':'セセリ','Lycaenidae':'シジミ','Nymphalidae':'タテハ','Papilionidae':'アゲハ','Pieridae':'シロ'}
    vals=data[data.panel=='S2A']
    for y,r in enumerate(vals.itertuples()):
        interval(ax,r,4-y,PLANT if r.label=='Lycaenidae' else WATER)
    ax.set(yticks=range(4,-1,-1),yticklabels=[f"{labels[r.label]}（{r.sample}）" for r in vals.itertuples()],ylim=(-.6,4.6),xticks=[-10,0,10,20])
    ax=axis(fig,[.725,.20,.245,.55],(-.005,.009),"全群集の科内傾きへの寄与")
    vals=data[data.panel=='S2B']
    for y,r in enumerate(vals.itertuples()):
        ax.barh(5-y,r.estimate,height=.37,color=PLANT if r.estimate>=0 else EARTH)
    ax.set(yticks=range(5,-1,-1),yticklabels=[f"{r.label}  ({r.host_score:.2f})" for r in vals.itertuples()],ylim=(-.65,5.65),xticks=[-.004,0,.004,.008])
    ax.tick_params(axis="y", labelsize=9.1)
    fig.text(.03,.035,"線は親流域ごとの予測誤差を再標本化した95%区間。",size=9,color=INK)
    fig.text(.53,.035,"括弧内は種の食草スコア。棒は全体の傾きを分けた点推定。",size=9,color=INK)
    save(fig,"fig2_butterflies.png")

def draw_water_and_flora():
    fig = canvas()
    panel(fig, .025, "A   川の生物と流域の植物相", "底生動物のみの広域比較と、水生2群を反復観測した流域。")
    panel(fig, .55, "B   植物相の栄養立地スコア", "232小流域・451流域期間。下水指標に沿った傾きを分解。")
    ax = axis(fig, [.23,.23,.265,.49], (-.19,.64), "調整済み相関係数")
    vals = data[data.panel == "1A"].set_index("group")
    groups = ["all", "outsideFR", "mean", "change"]
    for y, group in zip([3,2,1,0], groups):
        interval(ax, vals.loc[group], y, EARTH if group == "change" else WATER,
                 "s" if group == "change" else "o")
    ax.set(yticks=[3,2,1,0], yticklabels=["底生動物・欧州232流域","底生動物・仏を除く80流域",
           "水生2群・148流域の場所差","水生2群・同じ148流域の期間差"],
           ylim=(-.55,3.55), xticks=[0,.2,.4,.6])
    ax.axhline(1.5, ls="--",lw=.8,color="#bbc6c7")
    ax = axis(fig,[.687,.23,.282,.49],(-.025,.34),"下水指標1標準偏差あたりの傾き")
    vals=data[data.panel == "1B"].set_index("label")
    for y, label in zip([2,1,0], ["total","between_genus","within_genus"]):
        interval(ax,vals.loc[label],y,INK if label=="total" else PLANT)
    ax.set(yticks=[2,1,0], yticklabels=["全体","+ 属間の成分","+ 属内の成分"],
           ylim=(-.5,2.5), xticks=[0,.1,.2,.3])
    fig.text(.025,.05,"正の相関は、水域の状態が低いほど植物相の栄養立地スコアが高いことを示す。",size=9,color=INK)
    fig.text(.635,.05,"全体の傾き ＝ 属間の成分 ＋ 属内の成分。",size=9,color=INK)
    save(fig,"fig1_water_flora.png")


def draw_sources():
    fig=canvas()
    panel(fig,.025,"A   施設が報告した上流の年間負荷", "地点ごとの生物状態を、別地域で予測したときの改善。")
    panel(fig,.525,"B   処理水量の集計地点を変えた比較", "同一の454流域期間で、底生動物の予測を比較。")
    ax=axis(fig,[.18,.23,.28,.48],(-.07,1.55),"予測誤差の減少率（%）")
    vals=data[data.panel=="2A"].set_index(["label","group"])
    for i,label in enumerate(["benthos_P","benthos_N","algae_P","algae_N"]):
        for year,off,color,mark in [("2018",.105,WATER,"o"),("2022",-.105,EARTH,"s")]:
            ax.plot(vals.loc[(label, year),"estimate"],3-i+off,marker=mark,ms=6,color=color)
    ax.set(yticks=[3,2,1,0],yticklabels=["底生動物・リン","底生動物・窒素","底生藻類・リン","底生藻類・窒素"],
           xticks=[0,.5,1,1.5],ylim=(-.55,3.55))
    handles=[Line2D([],[],ls="none",color=c,marker=m,label=y) for y,c,m in
             [("2018年",WATER,"o"),("2022年",EARTH,"s")]]
    fig.legend(handles=handles,loc="lower left",bbox_to_anchor=(.14,.002),ncol=2,frameon=False)
    ax=axis(fig,[.70,.23,.27,.48],(-2,20),"予測誤差の減少率（%）")
    vals=data[data.panel=="2B"].set_index("label")
    for y,label in [(1,"basin_outlet"),(0,"confirmed_upstream")]:
        interval(ax,vals.loc[label],y,INK if y else WATER)
    ax.set(yticks=[1,0],yticklabels=["流域出口に集計","観測点の上流に限定"],xticks=[0,5,10,15,20],ylim=(-.5,1.5))
    fig.text(.52,.05,"横線は親流域を単位とした95%区間。A・Bで対象と横軸の範囲が異なる。",size=8.9,color=INK)
    save(fig,"fig2_source_geometry.png")


if __name__ == "__main__":
    draw_water_and_flora()
    draw_sources()
    draw_basins()
    draw_families()
