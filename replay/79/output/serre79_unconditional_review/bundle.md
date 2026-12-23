# 79 级离线复算包

解压后保持目录层级。数学说明从 [README.md](README.md) 开始。软件环境为 Python 3.12.4、python-flint 0.9.0、NumPy 2.2.0。依赖须预装，包内不带执行环境。核对时不需要网络、登录或原机器上的其他工作目录。

在解压目录的 output/serre79_unconditional_review 内执行以下命令。第一条只需 Python 标准库，第二条需上述两个数值库。保留断言，不要使用 -O。

~~~text
python -B -X utf8 verify79.py
python -B -X utf8 bundle.py --local
~~~

第二条在执行前后按解压目录顶层的 SHA256SUMS.txt 逐个校验。依次运行终判、特殊臂校算、三组水平和的高度矩阵、角度对应、角度微分、完整定位与解析秩。角度对应程序会重新写 angles.json。复算脚本检查其内容与入包时逐字相等，若仅换行符不同则恢复原换行符。

更长的复算可按各附录单独进行。加 --extended 可同时检查 forms/recheck.py、tate.py 和 forms/small.py 的 O8、O16 及中心复算，出错即停。生成式实验请在额外副本操作。descent/regen.py 重新构建两张表，height/run.ps1 重新统计三组水平和，后者另需 PowerShell 7 与可用的 Add-Type。PARI/GP 模符号生成程序及现成整数矩阵均已包括。默认复算直接读这些矩阵、水平和与先前生成的几何见证，未重建所有底层数学对象。

**Windows 复核注意事项**　本机复测使用 Python 3.12.4 和 python-flint==0.9.0。0.8.0 缺少 mul_low 方法。直接运行 forms/small.py 16 曾在所有断言通过后的垃圾回收阶段触发 Windows 0xc0000374。请使用以下入口单独复核 O16。它在独立进程使用 FLINT 的 FQ 后端，并显式保留原 FQ_NMOD 确定的定义多项式，包括 40 次域的 x^40 + x^17 + 2。这样保持相同域坐标、对比基准与所有原断言。本机已用此法得到相同结果并正常退出，原后端异常的底层成因未查明。--extended 也走此入口。其他小次数复算分别使用 forms/small.py 8 4 和 forms/small.py rest。

~~~text
python -B -X utf8 bundle.py --o16
~~~

归档仅按 bundle.py 的相对路径清单纳入本次数据、复算所需的旧模块与相关数学笔记。文献外链和旧笔记通向先前完整工程的链接不保证离线可达。旧笔记中其他素数的文件、原仓库历史、运行环境与历史对话均未打包。SHA256SUMS.txt 只保障包内文件的一致性。
