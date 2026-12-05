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

SeedRandom[numerics["seed"]];

(* 图：PNG（报告用）+ PDF，文件名带任务 ID *)
exportFig[name_String, g_] := (
  Export[FileNameJoin[{$figDir, name <> ".png"}], g, ImageResolution -> 200];
  Export[FileNameJoin[{$figDir, name <> ".pdf"}], g];
  name);

(* 数值结果：CSV，第一行为表头 *)
exportCSV[name_String, header_List, rows_List] :=
  Export[FileNameJoin[{$resDir, name <> ".csv"}], Prepend[rows, header], "CSV"];

(* 统一图样式 *)
$plotStyle = {ImageSize -> 520, Frame -> True, Axes -> False, BaseStyle -> {FontFamily -> "Helvetica", FontSize -> 12},
  GridLines -> Automatic, GridLinesStyle -> Directive[GrayLevel[0.9]]};
