# 验证范围 / Validation scope

本版保留现有精修、本地 A/B、经授权的官网 checkCIF 与中英文 Word 流程。新增二维式范围分流：普通小分子也能用刚性片段定位；原子齐全时先匹配元素，数量不同不自动编造组成、删原子或把单个分子图当整不对称单元。

本次用此前生成的模型作两个受控删原子恢复：理想苯环和理想高氯酸根，当前锚点/密度引导后运行原生 SHELXL。保留完整模型之外的删原子输入、所有候选与日志，HKL 不变；只读本次模板和不完整模型，测试不是新结构盲解。局部定位/试修时间不是完整交付耗时。没有新官网上传或 Token 计量。

此前局部片段版完成三个恢复试验和22项新增检查；轻原子筛选版完成本轮对照与故意错指认检查。这些受控试验不能推出复杂 MOF、团簇或柔性链的成功率。全量/针对性软件测试、打包验证和环境限制复测的精确记录见 docs/validation.json；测试数不是晶体数。

Runtime Python code matches the sealed local source. Both language packages are verified and the published archives are round-trip checked. Chemistry/current diffraction evidence remain first. The optional fragment tool is a local rigid heavy-atom candidate search, not whole-cell global solution or universal image-to-structure automation. No specimen inputs, models, private reports or executables are distributed. Old releases and academic licence 1.1 remain unchanged.
