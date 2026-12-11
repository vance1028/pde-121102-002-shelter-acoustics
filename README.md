# 安置点广播覆盖的声场与试听点安排

用于合成民用台架数据的数值工程。`protocol.md` 记录公开物理模型、参考和实验格式，`samples/scenarios.csv` 提供两套真实可读的合成来件。

语言环境为 C++17，编译器 clang++-14 14.0.6 及其 AddressSanitizer，Linux POSIX shell。运行 `sh run.sh reference normal` 和 `sh run.sh reference boundary` 复算独立均匀解析参考数据，输出场的极值和误差。运行 `sh run.sh asan` 对该解析夹具执行地址检查。输入不需要网络。

`fixture/calibration.cpp` 只实现已知均匀解析试验的核查，不能求任意几何、分区、边界或业务方案。实际数值求解与现场复核功能需由项目提供；可将其输出与参考 CSV 进行空间节点对照，并独立测量进程 RSS 和端到端时间。

运行 `sh run.sh inputs normal` 或 `sh run.sh inputs boundary` 可查看合成台架的输入区间；该入口不判断参数相容性或业务结果。
