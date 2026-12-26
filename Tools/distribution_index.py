"""從分配目錄建立 Markdown，或檢查既有索引。只需要 Python 標準函式庫。"""
import argparse
import json
from collections import Counter
from pathlib import Path
from uuid import UUID


BASE = Path(__file__).resolve().parents[1]
DOCS = BASE / "docs"
GROUPS = {
    "Base": ("基礎連續、計數與多元分配", "../README.md"),
    "Positive": ("正值、壽命與可靠度", "Positive.md"),
    "Real": ("實軸、有限區間與圓形", "Real.md"),
    "Discrete": ("整數、次序與等候時間", "Discrete.md"),
    "Vectors": ("向量、矩陣、聯合計數與排名", "Vectors.md"),
    "Noncentral": ("非中央分配與檢定統計量", "Noncentral.md"),
    "Composite": ("混合、截斷、設限與其餘組合", "Composite.md"),
}
BOOK = "https://github.com/usl-stat/USL-lean/blob/5b35a94bb3a51458638396734bfa54c126c70c37/library/methods/"


def index(rows):
    counts = Counter(r["group"] for r in rows)
    named = len(rows) - counts["Composite"]
    if set(counts) != set(GROUPS):
        raise ValueError("類別未在文件索引和分配目錄中同時出現")
    if len({r["api"] for r in rows}) != len(rows):
        raise ValueError("Swift 入口重複")
    for row in rows:
        for k in ("source", "test"):
            path = (BASE / row[k]).resolve()
            folder = "Sources" if k == "source" else "Tests"
            if not path.is_relative_to(BASE / folder) or not path.is_file():
                raise ValueError(row[k])
        if "bookCard" in row and UUID(row["bookCard"]).version != 7:
            raise ValueError(row["api"])
        if not all(v.strip() for v in row.values()):
            raise ValueError(row["api"])
    lines = [
        "# 分配索引", "",
        f"共 {named} 個具名分配入口與 {counts['Composite']} 種組合方式。"
        "按公開 Swift 入口計數。部分分配互為特例，中央與非中央卡方共用一個入口。"
        "請用中文名稱或 Swift 型別搜尋。各節附參數慣例、數值限制與可重現測試。", "",
        "以 [JSON](distributions.json) 保存對照。書卡連到 Robert 與 Casella 附錄 A 的分配族，"
        "同一張卡可涵蓋單變量和多變量特例。", "",
        "| 類別 | 入口數 | 用法 |", "| --- | ---: | --- |"
    ]
    for key, (title, link) in GROUPS.items():
        if not (DOCS / link).is_file():
            raise ValueError(link)
        lines.append(f"| [{title}](#group-{key.lower()}) | {counts[key]} | [說明]({link}) |")
    for key, (title, link) in GROUPS.items():
        lines += ["", f'<a id="group-{key.lower()}"></a>', "", f"## {title}", "",
                  f"[使用方式與限制]({link})", "",
                  "| 分配 | Swift 入口與實作 | 參數與支撐集 | 驗證 |",
                  "| --- | --- | --- | --- |"]
        for row in rows:
            if row["group"] != key:
                continue
            title_text = row["title"].replace("|", "&#124;")
            api = "[`{}`](../{})".format(row["api"], row["source"])
            params = row["parameters"].replace("|", "&#124;").replace("<", "&lt;")
            refs = "[測試](../{})".format(row["test"])
            if "bookCard" in row:
                refs += f' · [書卡]({BOOK}{row["bookCard"]}.yaml)'
            lines.append(f"| {title_text} | {api} | {params} | {refs} |")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="比對索引，保留原檔")
    args = parser.parse_args()
    records = json.loads((DOCS / "distributions.json").read_text(encoding="utf-8"))
    content = index(records)
    output = DOCS / "DistributionIndex.md"
    if args.check:
        if output.read_text(encoding="utf-8") != content:
            raise SystemExit("請重新執行 python3 Tools/distribution_index.py 更新分配索引")
    else:
        output.write_text(content, encoding="utf-8")
    print(f"分配索引共 {len(records)} 筆")
