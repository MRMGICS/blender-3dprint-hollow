---
name: blender-3dprint-hollow
description: Hollow a closed, printable STL in Blender at a requested wall thickness while preserving every exterior triangle and the original size. Use for STL 掏空、只打印外壳、保留外形减重、制作空心壳 for 3D printing. Produces an STL, an editable Blender file, and optional section previews.
---

# Blender 3D 打印空心化

适用于已有一个封闭实体的 STL。原始坐标和外表面是成品的一部分。保留原文件、放置方向、底面和外表面的每个三角形，只生成向内的空腔边界。薄于两倍目标壁厚的局部可能仍为实心。开底或排出孔属于不同的结构设计，按用户明确提出的开口位置与形式另行处理。

## 执行

1. 用用户给的壁厚。将厘米换算为毫米。STL 坐标默认按切片常用的毫米解释。若用户提供的实体尺寸与文件坐标冲突，先确认尺寸。
2. 查找 Blender 4.5 或更新版本。Windows 可查 PATH、安装位置、注册表或桌面快捷方式。以下依赖安装使用同一 Blender 附带的 Python，并使用独立的临时或缓存目录。已有可用依赖时复用该目录。预览需要 Pillow。
3. 运行 [hollow_stl.py](scripts/hollow_stl.py)。`$hollowEntry` 为技能下该脚本的绝对路径，`$hollowPackages` 为依赖目录，`$hollowSource` 为输入 STL。以下用 20 mm 举例。`--preview` 生成与已验证网格对应的两个等比例垂直剖面，可用于给用户确认。

~~~powershell
& $blenderPython -m pip install --only-binary=:all: --no-deps --target $hollowPackages scikit-image lazy-loader packaging 'Pillow>=10.1'
& $blenderExe --background --factory-startup --python-exit-code 1 --python $hollowEntry -- --input $hollowSource --thickness-mm 20 --packages-dir $hollowPackages --preview
~~~

可用 `--output-dir` 和 `--name` 指定输出位置和文件名主干。默认在输入旁创建 `<原名>-hollow-<壁厚>mm.stl` 和同名 `.blend`。如果同名文件已存在，选一个新名字。无需预览时省略 `--preview`，安装依赖时可省略 Pillow。输出 STL 采用二进制。输入为二进制时，原外表面三角面记录逐字节保留。输入为 ASCII 时，重新编码后的外表面坐标和绕序在 Blender 的 float32 网格精度下保持一致。

脚本以 Blender 的 BVH 测量内缩距离，用 marching cubes 生成内壁并自动过滤 `< 50 mm³`（且最长边 `< 8 mm`）的孤立微气泡噪点（至少保留主腔），然后验证壳体闭合、法线绕序、内外壁分离、取样壁厚和体积。若输入存在非流形边/顶点、退化面或外表自交，报错会附带问题总数及前 10 处坐标（mm）便于定位。重新导入 STL 并打开 Blender 文件后才发布结果。封闭空腔的内壁是同一实体上一层独立、朝内的边界。薄件无法形成空腔时，报告检查结果。极窄的空腔或取样误差可用较小的 `--grid-mm` 再算一次。对已有内腔、多物体或开口的输入，按用户要求另选建模方式。

## 交付

链接新 STL 和 Blender 文件，按需要展示剖面图。用脚本最后一行 JSON 报告标称和测得壁厚、几何体积减少比例。实际耗材和时间取决于切片填充、支撑和打印设置。平底朝下的封闭大空腔可在切片预览中检查顶面悬空和内部支撑。

