# Times New Roman 字体来源与重绘

`times32.exe` 为 Microsoft 早期 Core Fonts for the Web 的原始自解压包，来源为 SourceForge corefonts 项目的 `the fonts/final/times32.exe`：
https://sourceforge.net/projects/corefonts/files/the%20fonts/final/times32.exe

下载包 MD5：`ed39c8ef91b9fb80f76f702568291bd5`，与 https://github.com/bottlesdevs/dependencies/blob/main/Fonts/times32.yml 中登记值一致。微软历史字体页面亦列出此安装包和字体版本 2.82：https://web.archive.org/web/20020124085641/http://www.microsoft.com/typography/fontpack/default.htm 。字体受 Microsoft 授权条款约束，并非开源字体；使用或再分发前请核实适用条款。本目录保留未修改的原始安装包，不声称取得额外的再分发授权。

当前工作环境已将包内常规、粗体、斜体、粗斜体字体安装至 `~/.fonts/`，用于脚本绘图。换环境时可在确认许可后用 `cabextract -d ~/.fonts data/字体/times32.exe` 提取，然后 `fc-cache -f ~/.fonts`；脚本检测到字体缺失会报错而非静默替换。需安装 `cabextract` 和绘图库。
