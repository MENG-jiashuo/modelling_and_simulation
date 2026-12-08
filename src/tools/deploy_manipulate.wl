(* ::Package:: *)
(* src/tools/deploy_manipulate.wl — 把 T12 的 M3 交互图（manipT12）发布到 Wolfram Cloud，供报告中的链接使用
   运行：在仓库根目录（需要本机 Mathematica 已登录 Wolfram Cloud）
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/tools/deploy_manipulate.wl
   - 发布对象与 notebook 04 第 4 节完全相同：先 Get T12_interactive.wl，再部署其中的 manipT12。
   - Permissions -> "Public"：任何拿到链接的人都能打开和拖动滑块，不能修改。
   - 重复运行会覆盖同一个云对象，链接不变。删除：DeleteObject[CloudObject["boar-leopard-M3-explorer"]]。
   - T12_interactive.wl 运行时会重新导出 T12 的图和 CSV；内容不变，提交前用 git checkout 恢复即可。 *)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName], 2], "src", "init.wl"}]];
Get[FileNameJoin[{$projectRoot, "src", "experiments", "T12_interactive.wl"}]];

If[!TrueQ[$CloudConnected], Print["Not connected to the Wolfram Cloud; nothing deployed."]; Exit[1]];

page = Column[{
    Style["Wild boar and leopards (M3, saturating predation): interactive explorer", 16, Bold, FontFamily -> "Helvetica"],
    Style["DESE71019 Modelling and Simulation. Move a slider and release it to recompute. Parameters not on a slider are at baseline: r = 0.5 /yr, a = 0.015, e = 0.01, m = 0.2, N0 = 7000 head. Slider ranges are the checked ranges of the parameter table. Code and notebooks: https://github.com/MENG-jiashuo/modelling_and_simulation (notebook 04, section 4).",
      11, FontFamily -> "Helvetica", GrayLevel[0.3]],
    manipT12}, Spacings -> 1];

obj = CloudDeploy[page, CloudObject["boar-leopard-M3-explorer"], Permissions -> "Public"];
Print["deployed: ", First[obj]];
Print["permissions: ", Options[obj, Permissions]];
