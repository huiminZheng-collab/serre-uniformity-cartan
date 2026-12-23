"""Build the concise final-point certificate and the requested Chinese status file."""
from io79 import ROOT, atomic_json, atomic_text, read_json

p = 79
q = 317
bad = read_json(ROOT / "bad.json")
multiplicities = read_json(ROOT / "multiplicities.json")
good = read_json(ROOT / "q317.json")
inter = read_json(ROOT / "q317_intersections.json")
audit = read_json(ROOT / "audit.json")
assert audit["seven_cm_unique_in_complete_local_intersection"]
K = good["K"]
H = {int(k): v for k, v in good["H"].items()}
by_pair = {(x["label"], tuple(x["bad_branch"])): x for x in inter["preimages"]}
points = []
for D_text, expected in sorted(inter["expected_cm"].items(), key=lambda x: int(x[0])):
    D = int(D_text)
    x = by_pair[expected["q_label"], tuple(expected["bad_branch"])]
    raw = [x["q_raw"][str(k)] for k in K]
    points.append({
        "D": D, "j_integer": expected["j"], "q": q, "row": x["row"],
        "j_mod_q": int(x["label"]), "bad_s": x["bad_branch"][0], "bad_h": x["bad_branch"][1],
        "K": K, "q_raw_in_K_order": raw,
        "q_normalized_all": {str(k): raw[i] * pow(H[k], -1, p) % p for i, k in enumerate(K)},
        "bad_gamma": x["bad_gamma"], "bad_scaled": x["bad_scaled"],
        "fiber": x["fiber"],
    })
atomic_json(ROOT / "final_points.json", {
    "schema": "serre79-final-local-points-v1", "p": p, "q": q,
    "complete_local_intersection": True, "global_classification_proved": False,
    "points": points,
})
counts = good["counts"]
round_counts = [r["count"] for r in inter["rounds"]]
lines = [
    "# 79 级坏处与 317 完整局部表状态",
    "",
    "2026-12-22。`bad.json`、`q317.json`、`q317_intersections.json`、`final_points.json` 和独立 `audit.out` 均已生成。",
    "",
    "## 结论范围",
    "",
    "79 坏处参数与 317 处完整模点的局部交集恰好是七个已知 CM 点；这里使用完整 18 维模点标签和坏处参数，不是只比 j 或粗表。此结果完成局部定位证书。全局 X_ns^+(79)(Q) 分类还需要秩、高度/二次 Chabauty 和圆盘排除，当前目录没有把这些后续步骤冒充为已完成。",
    "",
    "## 79 坏处独立预检",
    "",
    "- 非平方元 nu=3，3^39=-1 (mod 79)。38 个偶数 Bernoulli/单位通道全部非零；审计用标准库有理数 Bernoulli 数独立复核。",
    "- 有理超奇异根为 s=15,17,21,64,69，j=0 普通。一般盘四个，各 79 个 h；j=1728 特殊盘一个，79 个 h；合计 395 个参数。六列标签 395 个互异。",
    "- 未约化 39 次多项式去掉 j^13 和 (j-1728)^19 后，得到 7 次超奇异多项式；五个一次因子与不可约二次因子 j^2+14j+62 均为重数一。原特殊根在 raw 因子中的 20 重有 19 重来自清除特殊分母，未误算为几何重数。",
    "- 特殊盘使用 a=-3u、b=2u*79*v、v^2=u*h，j=1728/(1-h*79^2)（模 79^3 核对），h=0 对应 D=-4。u=1 或 3 由 h 的平方类决定。没有套用一般 (j-s)/79 盘。",
    "- 额外自同构的专门读回：特殊盘第 k 列满足次数上限 (k+1)//2；四个一般盘满足一般上限 k+1。317 处 j=1728 的四个二次/四次扭曲模型全部列出。",
    "- 13 个有理 CM 判别式中，在 79 惰性的恰为 -4,-8,-11,-16,-19,-67,-163。",
    "",
    "## q=317 完整表",
    "",
    f"- 317 个 j 纤维，模型/扭曲总数 {counts['ordinary_twists'] + counts['supersingular_twists']}；普通 {counts['ordinary_twists']}，超奇异 {counts['supersingular_twists']}。",
    f"- 交换不可约 Cartan 标记 {counts['commutative_markings']}，反交换迹零标记 {counts['anticommutative_markings']}；分裂及 ramified 的零标记纤维也逐条保留在 fibers 元数据。",
    f"- 纤维不同模点数分布：{counts['fiber_size_statistics']}。非尖点 {counts['noncuspidal_moduli_points']}，尖点 {counts['cusps']}，总计 {counts['total_rows']} 行；完整 18 维行向量互异。",
    "- 每 16 个 j 原子写入 q317_chunks，已有块重验后续算。table317.txt 的 SHA256 与独立读回一致。",
    "",
    "## 每轮完整交集",
    "",
    "键序列 []、[2]、[2,4]、[2,4,6]、[2,4,6,8]、[2,4,6,8,10]、[2,4,6,8,10,12] 的计数为：",
    "",
    "    " + ", ".join(map(str, round_counts)),
    "",
    "初始数为 391*395=154445。第三列后恰剩七组，后三列不再变化。每轮 (row,s,h) 全部保存在 q317_intersections.json。",
    "",
    "## 最终七个完整模点",
    "",
    "R 的顺序为 K=(2,4,6,8,10,12,14,16,18,20,22,24,26,28,30,32,34,36)。行号从 1 起。",
    "",
    "|D|317 行|j mod 317|(s,h)|完整 R|",
    "|---:|---:|---:|---:|---|",
]
for x in points:
    lines.append(f"|{x['D']}|{x['row']}|{x['j_mod_q']}|({x['bad_s']},{x['bad_h']})|{x['q_raw_in_K_order']}|")
lines += [
    "",
    "这七行与七个 CM 中心的 (完整 317 模点, 79 坏处参数) 一一相等，故在完整局部交集中七 CM 唯一。D=-8 与 D=-163 的 j 在 317 都为 75，但分别是行 323 与行 44，直接证明只比 j 会混淆两点。",
    "",
    "## 失败、追加筛与未决事项",
    "",
    "- 317 已在第三列得到精确七组并通过独立读回，因此没有运行 1423；不是以计算中止充当零命中。",
    "- failure_q317_j0.json 保留首次把迹零固定结构数误写为 39 的断言反例；实际为 41，已修正并从头生成表。failure_audit.json 保留审计开发期失败记录；当前 audit.out 末尾为 AUDIT_OK。",
    "- 局部筛选不单独证明全局有理点分类。尚未完成：J_ns^+(79) 的秩与辅助素数条件、无迹对应和高度矩阵、各 CM 圆盘（尤其 -4 特殊盘）的全局一阶/深层排除。",
    "",
    "## 重放",
    "",
    "在本目录执行（禁止 -O）：",
    "",
    "    python -B -X utf8 replay79.py",
    "",
    "也可依次运行 direct79.py、multiplicity79.py、cartan79.py 317、sieve79.py 317、audit79.py 317。report79.py 只从已审计 JSON 重建 final_points.json 和本状态文件。",
]
atomic_text(ROOT / "STATUS_zh.md", "\n".join(lines) + "\n")
print("REPORT_OK", len(points))
