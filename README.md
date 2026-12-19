# 二维有场 Ising 模型的压强界

**AKF-0** · [研究手稿与证明](docs/results.md) · [整数系数表](data/D.csv) · [压强区间算例](results/examples.csv)

给定二维正方晶格最近邻铁磁 Ising 模型的前 $N$ 个强场系数，程序计算热力学极限无量纲压强 $p=-\beta f$ 的上下界。对任意正温和均匀实磁场，包括零场及临界点，切比雪夫重构满足

$$
 0\le U_{N+1}-p\le
 \frac{1-\tanh((N+1)\beta|h|)}{N+1}.
$$

[手稿](docs/results.md) 给出有限矩形系数公式、全场误差界、低温校正、临界阶数和其他解析推导。第 4 节只对照 Li 等人附录 E 的二维正方晶格结果。当前表示依赖逐阶格点计算，完整的有场闭式求和仍待解决。研究手稿尚未经过同行评审。

## 计算一个区间

使用 Python 3.9 或更高版本，无需安装第三方依赖。参数取 $u=e^{-4\beta J}$、$z=e^{-2\beta|h|}$，两者均在 $(0,1]$。输入分数或有限小数，零场取 `--z 1`。

```sh
python -B src/pressure.py --u 1/2 --z 1/2 --order 26
```

```text
Chebyshev     0.84685228495464 <= p <= 0.84685228550655
Moments       0.83870499833399 <= p <= 0.84685945858200
Intersection  0.84685228495464 <= p <= 0.84685228550655
```

三行分别给出切比雪夫重构、幂矩级数及两区间的交集。程序用有理数累计误差，并将十进制端点向外舍入。

## 从格点重算

```sh
python -B scripts/verify.py
python -B scripts/examples.py
python -B scripts/generate.py --order 26 --jobs 4
```

前两条检查独立枚举、递推、误差界和 12 组算例。第三条从矩形转移重新生成并逐项比较 377 个整数系数，耗时较长。复现范围详见手稿第 9 节。

## 署名与使用

- 源码和脚本按 [MIT](LICENSE) 许可。
- 文档及随附数据中受著作权保护的内容按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 许可。[完整许可条款](https://creativecommons.org/licenses/by/4.0/legalcode)
- 转载文档请注明 AKF-0、《二维有场 Ising 模型的压强、有限阶系数与误差界》、[项目地址](https://github.com/AKF-0/ising-pressure-bounds)和许可，并说明所作修改。引用的外部材料遵循各自许可。
