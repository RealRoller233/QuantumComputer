"""Plot the recorded 53S comparison only. No physics or sampling is re-run."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
from statistics import mean

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
from matplotlib.patches import FancyBboxPatch


def plot(folder):
    data = json.loads((folder/"summary.json").read_bytes())
    rows = defaultdict(list)
    for row in data["rows"]:
        key = row["case"].rsplit("_", 1)[0] if row["case"].startswith("D_") else row["case"]
        rows[key].append(row)
    fonts = {f.name for f in fontManager.ttflist}
    for family in ("Microsoft YaHei", "Noto Sans CJK SC", "PingFang SC", "SimHei"):
        if family in fonts:
            plt.rcParams["font.family"] = family
            break
    ink, muted, teal, coral = "#132c40", "#496378", "#087671", "#ba4c24"
    fig = plt.figure(figsize=(13.6, 7.8), facecolor="#f4f8fa")
    def label(x, y, content, size=12, color=ink, bold=False, align="left"):
        fig.text(x, y, content, va="center", ha=align, fontsize=size, color=color,
                 weight="bold" if bold else "normal")
    def rect(x, y, w, h, color):
        fig.add_artist(FancyBboxPatch((x,y), w,h, boxstyle="round,pad=0,rounding_size=0.009",
                                     facecolor=color, edgecolor="none", zorder=-1))
    label(.048,.931,"53S 对照实验   /   输运初温与门距如何影响纠错？",22,bold=True)
    label(.049,.863,"d = 3 表面码，3 轮存储，条件于无泄漏。表中为逻辑错误率，数值越低越好。",13,muted)
    rect(.036,.172,.472,.635,"white")
    rect(.522,.172,.442,.635,"white")
    label(.057,.755,"01    同一套脉冲，改变温度与门中心距",15,bold=True)
    label(.541,.755,"02    D 高温组，逐项改变门前输入",15,bold=True)
    def group(x, col1, col2, entries):
        label(x,.685,"场景",11,muted)
        label(col1,.685,"X 基",11,teal,True,"center")
        label(col2,.685,"Z 基",11,coral,True,"center")
        for i,(key,name) in enumerate(entries):
            y=.619-i*.075
            label(x,y,name,12,bold=key=="D_hot")
            for col, k, pale, dark in [(col1,"x_encoded","#e5f4f1",teal),(col2,"z_encoded","#fff0e9",coral)]:
                rate = mean(r[k] for r in rows[key])
                rect(col-.045,y-.030,.09,.06,dark if rate >= .20 else pale)
                label(col,y,format(rate, ".3%" if rate < .01 else ".2%"),12,
                      "white" if rate >= .20 else dark,True,"center")
    group(.057,.349,.445,[("B_cold","B    5 μK   ·   3.4 μm"),("B_hot","B    202 μK   ·   3.4 μm"),
                            ("D_cold_34","D    5 μK   ·   3.4 μm"),("D_cold","D    5 μK   ·   3.6 μm"),
                            ("D_hot_34","D    202 μK   ·   3.4 μm"),("D_hot","D    202 μK   ·   3.6 μm")])
    group(.541,.806,.902,[("D_hot","四步搬运基线"),("D_static_hot","等时长静止"),
                           ("D_no_doppler","关闭多普勒项"),("D_pin","位置固定到阱中心"),
                           ("D_pin_no_doppler","固定位置并关闭多普勒项")])
    label(.541,.242,"右表均为 3.6 μm。各项影响有交互，不能相加。",10,muted)
    label(.047,.113,f"B 使用一组热样本。D 取同一布局的 {data['repeats']} 组热样本均值，每组每基 {data['qec_shots']:,} 次。高温实际为 {data['hot_k']*1e6:.3f} μK。",11,muted)
    label(.047,.064,"D 的 3.4 μm 对照只平移门前样本，保留原有偏移、速度和存活标记。结果为模型计算，物理验证待完成。",11,muted)
    fig.savefig(folder/"comparison.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    plot(parser.parse_args().folder)
