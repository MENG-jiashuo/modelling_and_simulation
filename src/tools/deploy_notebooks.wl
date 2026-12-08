(* ::Package:: *)
(* src/tools/deploy_notebooks.wl — 把 notebooks/01–05 原样（含已保存的输出）发布到 Wolfram Cloud，供报告附录 A 的链接使用
   运行：在仓库根目录（需要本机 Mathematica 已登录 Wolfram Cloud）
     "/Applications/Wolfram.app/Contents/MacOS/wolframscript" -file src/tools/deploy_notebooks.wl
   - 不重新计算：直接上传 .nb 文件内容，与仓库中的文件一致。
   - Permissions -> "Public"：任何拿到链接的人都能在浏览器中查看（不需要登录），不能修改。
   - 云端副本只用于阅读；重新运行需要仓库中的 src/（notebook 用 NotebookDirectory[] 找 src/init.wl）。
   - 重复运行会覆盖同一组云对象，链接不变。删除：DeleteObject[CloudObject["DESE71019/<名字>.nb"]]。 *)

root = ParentDirectory[DirectoryName[$InputFileName], 2];
names = {"01_M0_M1_M1b", "02_numerics", "03_M2_M3", "04_interventions_ensemble", "05_M5_chaos"};

If[!TrueQ[$CloudConnected], Print["Not connected to the Wolfram Cloud; nothing deployed."]; Exit[1]];

Do[
  Module[{nb = Get[FileNameJoin[{root, "notebooks", name <> ".nb"}]], obj},
   obj = CloudDeploy[nb, CloudObject["DESE71019/" <> name <> ".nb"], Permissions -> "Public"];
   Print[name, "  ->  ", First[obj], "   permissions: ", Options[obj, Permissions]]],
  {name, names}];
