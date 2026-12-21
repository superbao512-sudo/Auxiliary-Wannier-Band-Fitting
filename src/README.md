# AWBF 模块

入口 AWBF.py 负责命令行、菜单和任务分发。workspace 与 config 处理路径、模板和参数。default_inputs 是 input.dat 的内置副本，两者需同步更新。provenance 记录每次运行。validation 调用实际数据读取器做预检。

models 定义数据对象。utils 组织 VASP、QE 和 EPW 文件读取以及建议生成。projection_validation 检查数据和输入来源。empirical 保存沿用的投影与选窗规则。plotting 绘制 PDOS 和能带。fit_quality 负责能带匹配与原始评分，fit_validation 独立报告数据质量风险。其余小模块保留分功能调用入口。

修改 I/O 后应分别运行测试和同参回归。调整经验规则需要单独评审，不能通过更新源码摘要来掩盖规则变化。
