# 使用流程

从包根目录运行。先建立 Python 3.9+ 环境并安装 `requirements.txt`；命令中的路径由当前案例提供，不使用包作者的目录。所有输出已存在时需显式 `--force` 才能覆盖。数据文件及适用范围见 [SOURCES.md](../data/SOURCES.md)。

1. 询问并记录工作目录、`<mesh.2dm>`、网格 XY 坐标系、开边界 `NS` 编号、深度来源、目标 FVCOM 版本及可用 sigma 配置。先运行：

```text
python scripts/inspect_2dm.py <mesh.2dm> --output <work>/mesh-inspection.json
python scripts/convert_2dm.py <mesh.2dm> --output-dir <work>/input --case <case> --coordinates lonlat --open-string <NS-index> --obc-type <type>
```

仅当确实启用海绵层时，补充 `--sponge-radius-m` 和 `--sponge-coefficient`。投影坐标不能直接使用下述经纬度插值脚本，需先完成坐标转换或适配。

2. 询问是否有外源水深、最小水深及数值。若选包内 ETOPO 且覆盖网格，使用两片中的所需文件；`--source` 可重复。设置下限时才追加 `--minimum-depth-m <metres>`：

```text
python scripts/make_etopo_dep.py --mesh <mesh.2dm> --source <etopo-tile.nc> --coordinates lonlat --output <work>/input/<case>_dep_external.dat --report <work>/depth.json --neighbors 4 --idw-power 2 --max-distance-km <km>
```

3. 询问谱潮相位偏移、时间原点和最大插值距离。FES 文件目录默认为包内 `data/fes`，也可用用户自己的完整数据。`time_origin` 必须是 UTC 的 `YYYY-MM-DDTHH:MM:SS.000000`，时区偏移只改相位数值：

```text
python scripts/make_fes_obc.py --mesh <mesh.2dm> --obc <work>/input/<case>_obc.dat --fes-dir data/fes --time-origin <UTC-time-origin> --timezone-offset-hours <hours> --max-distance-km <km> --output <work>/input/<case>_spectide.nc --report <work>/tide.json
```

4. 询问 sigma、使用哪个 DEP、月气候态起止年月、最大距离和超距策略。`--distant-policy` 可选 `error`、`use`、`repeat-previous-layer`；是否使用超距格点由用户决定：

```text
python scripts/make_climatology_tsobc.py --mesh <mesh.2dm> --obc <work>/input/<case>_obc.dat --dep <depth.dat> --sigma <sigma.dat> --source data/cmems/monthly_climatology.nc --start-month <YYYY-MM> --end-month <YYYY-MM> --neighbors 4 --idw-power 2 --max-distance-km <km> --distant-policy <policy> --output <work>/input/<case>_tsobc.nc --report <work>/tsobc.json
```

示例 sigma 设置在 `assets/sigma-geometric-5-levels.dat`，只有目标模型也采用该设置时才使用。温盐源为 12 个月气候态，并非输出年份的年际实测变化。运行前检查模型起止时间是否落在强迫首末记录内。
