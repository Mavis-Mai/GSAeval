"""Small standalone CSQ reports populated solely from current-run data."""
import shutil
from pathlib import Path

import pandas as pd

if __package__:
    from .csq_inputs import atomic_text
else:
    from csq_inputs import atomic_text


def _figure(out, source, name):
    destination = Path("Template.md/_v_images")/name
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, destination)
    out.write(f"\n![CSQ](_v_images/{name})\n")


def report_pairs(path, version, mode, plotted):
    table = pd.read_csv(path, sep="\t", dtype={"GeneA":str, "GeneB":str}, keep_default_na=False)
    with atomic_text("Template.md/CSQ2sp-template.md") as out:
        out.write(f"# CSQ 双物种比较\n\n算法版本 {version}，配对方式 {mode}。"
                  f"共 {len(table)} 对同源转录本获得结构评分。\n")
        if table.empty:
            out.write("\n没有可评分的配对。请检查同源匹配和结构库中的转录本 ID。\n")
            return
        out.write(f"\nCSQ 第一四分位数为 {table.CSQ.quantile(.25):.3f}。\n")
        if plotted:
            _figure(out, "CSQ-density.png", "CSQ2sp.png")
        for title, ascending in [("最高分", False), ("最低分", True)]:
            ranked = table.sort_values("CSQ", ascending=ascending, kind="stable").head(10)
            out.write(f"\n## {title}的同源转录本\n\n")
            columns = ["GeneA","GeneB","cdsA_number","cdsB_number","CSQ"]
            out.write(ranked[columns].replace(r"\|",r"\\|",regex=True).to_markdown(
                index=False, disable_numparse=True)+"\n")


def report_families(prefix, version, library):
    scored = pd.read_csv(f"{prefix}_max_CSQ.txt", sep="\t", keep_default_na=False)
    with (Path(prefix).parent/"Missing_busco.id").open() as handle:
        missing = sum(bool(line.strip()) for line in handle)
    with atomic_text("Template.md/CSQ-template.md") as out:
        out.write(f"# CSQ 参考家族评估\n\n算法版本 {version}，参考库 {library}。"
                  f"共有 {len(scored)} 个家族获得评分，{missing} 个家族缺少匹配。\n\n")
        if scored.empty:
            return
        out.write("下表的比例以获得评分的家族数为分母。\n\n")
        counts = scored.label.value_counts().reindex(["Good","Moderate","Poor"], fill_value=0)
        out.write(pd.DataFrame({"家族数": counts, "百分比": (counts*100/len(scored)).round(2)})
                  .rename_axis("分类").to_markdown()+"\n")
        _figure(out, f"{prefix}_busco_pie.png", "CSQ.png")
