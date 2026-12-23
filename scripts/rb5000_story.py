"""Build narration from this experiment, without an online voice service."""
import csv
import json
from pathlib import Path

root = Path("runs/acceptance")
film = Path("runs/film")
film.mkdir(parents=True,exist_ok=True)
summary = json.loads((root/"summary.json").read_text("utf8"))
rows = list(csv.DictReader((root/"trials.csv").open(encoding="utf8")))
first = rows[0]
example = next((row for row in rows if row["rank"] and int(row["rank"])>0),first)
low,_,median,_,high = summary["singles_percentiles_0_5_50_95_100"]
n = len(rows)
full = summary["full"]["successes"]
hit = summary["single"]["successes"]
ran = summary["patch_available"]["successes"]
errors = summary["logical_errors"]["successes"]
wrong = summary["read_errors"]
lines = [
"从一束铷原子出发，最后能留下多少颗单原子？",
"我们让同一批原子，走过从冷却到经典译码的十一个环节。",
"先看零号批次。二维磁光阱筛选横向速度合适的原子。",
"三维磁光阱再捕获慢原子，形成一团冷原子云。",
"偏振梯度冷却，把模型温度从一百七十微开尔文降到约二十五微开尔文。",
"在这个假设装置里，一万两千一百个光镊共同接收原子。",
"橙色位置抓到了多颗原子。我们模拟成对损失，再扣除额外损失。",
f"零号批次最后有{first['singles']}个光镊，恰好各留下一颗原子。",
"接下来，保留主阵列中已就位的原子，从外围储备区补空位。",
"每条路径沿光镊之间的通道移动。补位最多再做两轮。",
f"经过搬运和等待，零号批次的主阵列，最终留下{first['main']}颗。",
"我们保留空位记录。只要局部区域完整，就可以继续纠错教学。",
f"看第{example['batch']}号批次。按从中心向外的顺序，逐一检查候选区域。",
f"第{int(example['rank'])+1}个候选区域可用。九颗数据原子和八颗辅助原子，组成局部表面码。",
"量子门产生校验信息。三轮校验中，每轮读取八颗辅助原子。",
"最后读取九颗数据原子，合计三十三次荧光判读。",
"柱子的高度代表光子计数。达到阈值，判为亮态。",
"经典译码器根据这些判读推断错误，模拟真值仅用于事后核对。",
f"回到全部{n}批。单原子化后的最低值为{int(low)}颗。",
f"共有{hit}批达到五千颗的门槛。这是模拟结果，尚未经过实物标定。",
f"主阵列排满了{full}批。共有{ran}批完成局部纠错教学。",
f"其中{errors}批出现逻辑错误。完整的成功和失败记录，都可以逐批复核。"]
if __name__=="__main__":
    (film/"lines.txt").write_text("\n".join(lines),encoding="utf8")
