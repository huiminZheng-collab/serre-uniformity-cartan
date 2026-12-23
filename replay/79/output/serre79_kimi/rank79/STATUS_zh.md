# 79 级属数、模符号与 Hecke 预检状态

## 已确认结论

目标正新部分维数为 **228**。两条独立公式核对一致：

- `X0(79^2)` 的 PSL2 指数为 6320，二阶、三阶椭圆点数为 0、2，尖点数为 80，故属数为
  `1 + 6320/12 - 2/3 - 80/2 = 487`。
- `X0(79)` 的属数为 6。判别式 `-4*79^2` 的既约原二次型数目为 40，即 Fricke 不动点数；正商属数为 `(2*487+2-40)/4 = 234`，减去旧部分 6 得 228。
- 非分裂 Cartan 正规化子直接核对：PSL2(F_79) 中指数为 3081，二阶、三阶椭圆点数为 41、0，尖点数为 39，故 `1 + 3081/12 - 41/4 - 39/2 = 228`。`dimension_check79.py` 穷举 246480 个群元素及 80 个正规化子元素验证这些计数。
- PARI/GP 给出 6241 级单符号空间维数 527、Fricke 迹 19，正空间维数 `(527+19)/2=273`；旧单符号空间维数 7。辅助 `R_7(T_7)` 投影在模 317 下的秩为 228。

## q=317：可用，T7 替代非单谱的 T317

所有下列行列式和特征多项式均在 **228 维正新块的 F_317 限制**上计算：

- `T_317`：`det(T)=30`，`det(I-T)=137`，两者均非零。因此 `T_317`、`I-T_317` 可逆。由 `#J(F_q) = det((q+1)I-T_q)`，模 q 化为 `det(I-T_q)`，故 `317` 不整除 `#J(F_317)`，普通性预检通过。早期日志曾把偶数维的 `det(T)` 误写为 `-P(0)=287`；正确公式为 `(-1)^228 P(0)=30`，不影响可逆性。
- `T_317` **不是单谱算子**：特征多项式与其导数的 gcd 次数为 60。完整特征多项式存于 `T317_mod.json`，因子及重数存于 `centralizer317.json`。二重因子的次数为 2、4、4、10、16、24。
- 改用同一空间上的 `T_7`：特征多项式与导数互素，重根缺陷为 0；`det(T_7)=82`，`det(I-T_7)=136`。种子 0 的 Krylov 矩阵秩为 228。
- 已求出并验证 `T_5` 和 `T_317` 在 `F_317[T_7]` 中的坐标，即它们位于 `T_7` 的中心化子坐标代数内。见 `centralizer317.out` 和 `centralizer317.json`。
- 因 317 已可用，没有运行 q=1423。

## 完整有理秩上界：已完成

结论为 **`rank J_ns^+(79)(Q) <= 228`**。这里使用 Dogra–Le Fourn 命题 7.1 的逐模因子秩定理，不假设 BSD；该计算不给出下界，也不断言有理秩等于 228。

- `generate79.py` 按单个算子分任务，GP 使用 512 MB 栈和单线程环境；矩阵先写临时文件，成功后原子改名。中断后重跑同一命令会跳过完整矩阵。
- 已生成 Fricke、`T_317` 及全部 21 个小于 79 的素数 Hecke 算子的精确 527×527 整数矩阵。23/23 个生成日志均有 `END`，错误日志为空。`matrix_check79.py` 已验证 Fricke 对合性、迹 19 以及 `F,T_5,T_7,T_317` 的两两交换性。
- `ambient79.py` 构造并保存 `block79.json`：527×228 精确整数 Krylov 块，种子 0，模 317 秩 228。检查点绑定输入文件 SHA-256，可从该块续算。
- 精确有理求解输出 `integral79.json`，日志以 `PASS` 结束。`T_7` 的首一 228 次多项式与模 317 特征多项式一致，和旧/边界辅助多项式互素；其有理不可约因子次数为 **6、24、30、72、96**。全部 21 个低级 Hecke 坐标均已重构，并回代验证 527 行精确方程。
- `rank79.py` 对每个因子的全部实根计算 `L'(f,1)` 的 Arb 区间。768 和 1024 位均为 **228/228 verified**；前 78 项的几何余项上界为 0.0155500132869034，扣余项后的最小严格下界为 **0.41453642896389482590**，出现在 72 次因子。`rank79.out` 以 `END` 结束，`rank79.err` 为空。逐因子求和即得上界 228。

## 重放入口与依赖

环境：Windows，PARI/GP 2.15.5，Python 3.12.4，python-flint 0.9.0。脚本均在本目录运行，旧 73 级档案只读。

```bash
python -I -B -X utf8 dimension_check79.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 gp -q -f -s 256M dimensions79.gp
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 gp -q -f -s 128M old79.gp > old79.out
python -B generate79.py 0 5 7 317
python -B generate79.py 2 3 5 7 11 13 17 19 23 29 31 37 41 43 47 53 59 61 67 71 73
python -B matrix_check79.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B screen79.py 317 > aux317.out
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B centralizer317.py > centralizer317.out
python -B ambient79.py
python -B block_check79.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B rank79.py 79 > rank79.out
```

精确输入为 `old79.gp`、`make_matrix79.gp`、`old79.out`、`matrix0.txt`、全部小于 79 的素数 `matrix*.txt`、`matrix317.txt` 及本目录 Python 脚本；核心中间数据为 `block79.json`、`integral79.json`。35 个核心输入/脚本/检查点的哈希存于 `SHA256SUMS.txt`（已用 `sha256sum -c` 验证）。生成日志为 `generate79.log`、`generate79_primes.log`、`matrix*.out`、`matrix*.err`；属数日志为 `dimensions79.out`、`dimension_check79.out`；317 主日志为 `aux317.out`；最终秩日志为 `rank79.out`。


## 普通 CM 对数补足下界

本目录的解析计算自身只给上界。后续 `closure79/direct79.out` 已给出 −4、−11、−16、−67 四组普通 CM 的切向量、对数和 Cartier 行；主代理 `../check_logranks79_main.py` 用曲线 T7 独立重建 Krylov 矩阵，四者均秩228，行列式为140、116、241、261。结合上述解析上界，现有证据给出有理秩恰为228，而不只是至多228。该下界依赖普通对数与有理 CM 除子类的正确识别。
