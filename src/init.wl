(* ::Package:: *)
(* src/init.wl — 统一加载入口：notebook 与 src/experiments/*.wl 都先 Get 本文件。
   不使用绝对路径：根目录由本文件位置推出（CLAUDE.md §8）。 *)

$projectRoot = ParentDirectory[DirectoryName[$InputFileName]];
$srcDir = FileNameJoin[{$projectRoot, "src"}];
$figDir = FileNameJoin[{$projectRoot, "figures"}];
$resDir = FileNameJoin[{$projectRoot, "results"}];

Get[FileNameJoin[{$srcDir, "params.wl"}]];
Get[FileNameJoin[{$srcDir, "models.wl"}]];
Get[FileNameJoin[{$srcDir, "analysis.wl"}]];
Get[FileNameJoin[{$srcDir, "integrators.wl"}]];

SeedRandom[numerics["seed"]];

(* 导出时固定用浅色外观：macOS 处于 dark mode 时，前端会把带图例/Column 的图渲染成深色背景、白色文字。
   只临时修改本会话（$FrontEndSession，不写入用户偏好），导出后恢复原值。 *)
SetAttributes[withLightFE, HoldFirst];
withLightFE[expr_] := Module[{old, res},
  old = UsingFrontEnd[CurrentValue[$FrontEndSession, LightDark]];
  UsingFrontEnd[SetOptions[$FrontEndSession, LightDark -> "Light"]];
  res = expr;
  UsingFrontEnd[SetOptions[$FrontEndSession, LightDark -> old]];
  res];

(* 图：PNG（报告用）+ PDF，文件名带任务 ID *)
exportFig[name_String, g_] := withLightFE[
  Export[FileNameJoin[{$figDir, name <> ".png"}], g, ImageResolution -> 200];
  Export[FileNameJoin[{$figDir, name <> ".pdf"}], g];
  name];

(* 数值结果：CSV，第一行为表头 *)
exportCSV[name_String, header_List, rows_List] :=
  Export[FileNameJoin[{$resDir, name <> ".csv"}], Prepend[rows, header], "CSV"];

(* 统一图样式 *)
$plotStyle = {ImageSize -> 520, Frame -> True, Axes -> False, BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 12},
  GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.9]]};
