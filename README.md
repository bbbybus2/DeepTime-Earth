# DeepTime Earth · 深时地球

把时间拨回 2 亿年前，转动地球，观察盘古大陆边缘的俯冲带。再沿时间轴向今天推进，比较大陆分离、洋盆扩张与火山活动的位置关系。

![2 亿年前的地球重建，右侧为地质年代和事件，底部为时间轴](docs/atlas.png)

*200 Ma · 地幔参考系。图中洋底年龄与板块边界来自模型重建。*

## 可以探索什么

- **板块运动**　查看过去 18 亿年的大陆位置、洋中脊和俯冲带。在球面与平面投影间切换，或固定某一板块观察相对运动。
- **岩浆活动**　对比大火成岩省、现今热点、观测到的海山链及模型预测的热点轨迹。
- **地幔结构**　叠加 2,800 km 深处的低剪切波速区轮廓，查看板块重建与深部结构的空间关系。

[浏览器端](src/)用 JavaScript 和 D3 绘图，[构建脚本](scripts/)用 Python 与 pyGPlates 处理模型。打包后可以直接打开单个 HTML 文件。仓库提供源码、事件和地名表以及预览图，完整重建需要另行准备外部模型。

## 先验证板块旋转

安装 Python 依赖，并把 [Müller 等的地幔参考系模型](https://doi.org/10.5281/zenodo.17142287) 解压到 `raw_data/plate_model/muller2025/`。该目录下应能直接看到 `Rotations/`、`Topologies/` 和 `StaticPolygons/`。以下命令从仓库根目录执行，需要 Python 和 Node.js。

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
mkdir -p build
MODEL=raw_data/plate_model/muller2025
python scripts/build_rotations.py "$MODEL" build/rotations.json build/rotation_tests.json
node scripts/test_rotation.js build/rotations.json build/rotation_tests.json
```

本次用 pyGPlates 1.0.0 做了 6,000 组对照。4,091 组在两端均没有可用旋转，1,909 组能比较坐标。其中 1,908 组误差小于 0.001°。板块 22602 在 120.6 Ma 的一组误差约为 0.003°，位于上级板块切换参考板块的时刻。需要精确坐标时请用原模型复核。测试脚本会打印差异，判断时请查看 `bad`、`missJs` 和 `missPy`。

## 构建完整图集

继续使用上面的环境和 `MODEL` 变量。另行准备以下输入，外部数据的使用和引用按各自来源说明执行。

| 目录 | 输入 |
| --- | --- |
| `raw_data/igneous/` | [GPlates GeoData](https://www.earthbyte.org/gplates-2-3-software-and-data-sets/) 中 Johansson et al. (2018) 与 Whittaker et al. (2015) 的两个 GPMLZ 文件，文件名见下方命令 |
| `raw_data/agegrids/` | Müller et al. (2025) 的洋底年龄 NetCDF 文件。可在空目录里执行 [下载脚本](scripts/download_agegrids.sh)，脚本会向当前目录写入多个网格文件 |
| `raw_data/ics_chart/chart.ttl` | [国际地层委员会年代地层表](https://github.com/i-c-stratigraphy/chart) 的 Turtle 文件 |
| `raw_data/tomography/` | S40RTS、SEISGLOB2、SEMUCB-WM1、SGLOBE-rani、SP12RTS、TX2011 的 `*_dvs.nc` 网格，变量格式见 [build_llsvp.py](scripts/build_llsvp.py) |

```bash
npm ci --ignore-scripts
python scripts/build_topologies.py "$MODEL" build/topologies.json
python scripts/build_static.py "$MODEL" scripts/data/labels.json build/static.json
python scripts/build_volcanics.py "$MODEL" \
  raw_data/igneous/Johansson_etal_2018_VolcanicProvinces_v2.gpmlz \
  raw_data/igneous/Whittaker_etal_2015_LIPs.gpmlz scripts/data build/volcanics.json
python scripts/build_timescale.py raw_data/ics_chart/chart.ttl build/timescale.json
python scripts/build_agegrid.py raw_data/agegrids build/agegrid.json
python scripts/build_llsvp.py raw_data/tomography build/llsvp.json
python scripts/assemble.py
```

用浏览器打开 `dist/index.html`。如果已有七个图层 JSON，只需安装前端依赖并执行最后一步。

## 解读边界

时间轴可以连续播放，板块边界由离散的拓扑快照插值得到。热点轨迹假设热点在地幔参考系内固定，深部低速区也按固定轮廓展示。前寒武纪洋盆和古老火山事件的位置不确定性较大。图层重合本身不能证明成因。具体参考文献见图集的「说明」及[事件与图层目录](scripts/data/)。
