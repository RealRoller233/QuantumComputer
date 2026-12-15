"""运行留痕：配置加载、运行元数据、结果落盘。

每次运行保留：实际配置、随机种子、依赖版本、开始时间、平台与耗时。
工作区未提交时记录 dirty 状态；正式验收使用可定位的干净版本。
"""
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

import matplotlib
import numpy as np
import scipy


def load_config(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def git_state(repo_root):
    """返回 (commit, dirty)。不在 git 仓库内时返回 ('not-a-repo', None)。"""
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=repo_root,
                                capture_output=True, text=True, timeout=10).stdout.strip()
        dirty = bool(subprocess.run(["git", "status", "--porcelain"], cwd=repo_root,
                                    capture_output=True, text=True, timeout=10).stdout.strip())
        return commit or "unknown", dirty
    except (OSError, subprocess.SubprocessError):
        return "not-a-repo", None


def run_metadata(repo_root, config_paths, seed, extra=None):
    commit, dirty = git_state(repo_root)
    meta = {
        "started_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "processor": platform.processor(),
        "logical_cpu_count": os.cpu_count(),
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "matplotlib": matplotlib.__version__,
        "config_paths": {name: str(path.relative_to(repo_root)) for name, path in config_paths.items()},
        "seed": seed,
        "git_commit": commit,
        "git_dirty": dirty,
    }
    if extra:
        meta.update(extra)
    return meta


def begin_run(outdir, repo_root, config_paths, seed, configs, extra=None):
    """建立全新运行目录并写入四套配置副本与元数据。"""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=False)
    (out / "config_used.json").write_text(json.dumps(configs, indent=2, ensure_ascii=False),
                                          encoding="utf-8", newline="\n")
    meta = run_metadata(repo_root, config_paths, seed, extra)
    (out / "run.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False),
                                  encoding="utf-8", newline="\n")
    return out


def finish_run(outdir, t0, report):
    report = dict(report)
    report["finished_at"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    report["elapsed_s"] = round(time.time() - t0, 3)
    with open(Path(outdir) / "report.json", "w", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, indent=2, ensure_ascii=False)
    return report


def use_headless_backend():
    matplotlib.use("Agg")
    # Windows 上 DejaVu Sans 不含中日韩字形，需显式指定中文字体
    matplotlib.rcParams["font.family"] = "sans-serif"
    matplotlib.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    matplotlib.rcParams["axes.unicode_minus"] = False


def savefig(fig, path, dpi=160):
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    print("  wrote", path)
