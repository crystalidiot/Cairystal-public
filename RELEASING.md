# 发布更新 / Release maintenance

每次更新都追加日期和具体内容，不依赖聊天记录。功能完成日期与首次公开日期可以不同，按事实区分。

1. 保留当前稳定源、旧发行包和已有任务的固定执行版本。在独立目录修改、实际测试；不要把测试数写成晶体数或把局部耗时写成全流程耗时。
2. 在 `docs/release_history.json` 顶部追加更新：`id`、`date`（Asia/Shanghai 日期）、`release`、`status`、简短中英文内容。历史条目保留；补写旧条目需核对原发布/测试记录，无证据日期不猜。
3. 同步中英文 `release_info.json`、`Cairystal/VERSION.json`、`downloads/current.json`、README 和 CITATION。源与包清单、许可证和依赖声明一起核对。
4. 运行 `python -B tools/release_notes.py --root . --write` 更新 CHANGELOG 和中英文首页的受管版本区块；打包后再去掉 `--write` 检查。测试/打包流程若发现更新日志或版本不一致，应先修正再发布。
5. 只发布审核后的代码、技能说明和安装交接文件；客户输入、结构坐标、历史晶体答案、实测 HKL、电脑配置、密钥和第三方程序不随包公开。校验 ZIP 解压后的源码和哈希，保留旧 Release。
6. 按本次用户授权发布到 GitHub，在 Release 正文给出本次日期、内容和验证范围。写入发布回执，验证远端提交与附件哈希；仅在完成后报告发布成功。

Append a dated, specific bilingual entry for every update; distinguish local change dates from first publication. Preserve previous entries/releases and pinned jobs, synchronize all version metadata, generate/check CHANGELOG with `tools/release_notes.py`, test and verify archives, and publish only the reviewed distribution within the user's authorization. Never include specimen/private data or claim unmeasured performance.

仓库文档修正使用 `status: documentation`，不改技能构建号或已发布包；只进入仓库 CHANGELOG。包内 CHANGELOG 固定为对应功能发行记录。首页版本、日期、最新说明从最新 `status: release` 条目生成，禁止全文替换历史版本号。运行 `python -B -m unittest discover -s tools -p "test_release_notes.py"` 验证首页同步。

Repository-only corrections use `status: documentation` and do not mutate skill builds or published archives. They appear only in the repository changelog; the bundle changelog remains pinned to functional releases. Homepage managed blocks use the latest release entry. Do not globally replace historical versions.
