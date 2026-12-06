(* ::Package:: *)
(* src/tools/nbtools.wl — 生成并执行 notebook 的共用工具（build_nb02 / build_nb03 使用；build_nb01 是早先的独立版本，逻辑相同）
   notebook 只负责加载 src/ 的代码并展示结果；计算逻辑全部在 src/。
   执行方式：在内核中逐格求值，把 Print 与输出写成 Print/Output 单元。
   UsingFrontEnd + NotebookEvaluate 在 wolframscript 下会死锁（内核与前端互相等待），所以不用。
   NotebookDirectory[] 在脚本中无定义，执行时临时让它返回 notebooks/ 目录。 *)

nbRoot = ParentDirectory[DirectoryName[$InputFileName], 2];

txt[s_String] := Cell[s, "Text"];
in[s_String] := Cell[s, "Input"];
sec[s_String] := Cell[s, "Section"];

setupCell = in["$projectRoot = ParentDirectory[NotebookDirectory[]];\nGet[FileNameJoin[{$projectRoot, \"src\", \"init.wl\"}]];\n{$Version, numerics[\"seed\"]}"];

evalCells[cl_List] := Module[{out = {}, printed, res},
  Do[
    If[MatchQ[cell, Cell[_String, "Input", ___]],
      printed = {};
      res = Block[{Print = Function[Null, AppendTo[printed, Row[{##}]], HoldAll],
                   NotebookDirectory = (FileNameJoin[{nbRoot, "notebooks"}] <> $PathnameSeparator &)},
        ToExpression[cell[[1]]]];
      AppendTo[out, cell];
      Scan[AppendTo[out, Cell[BoxData[ToBoxes[#, StandardForm]], "Print"]] &, printed];
      If[res =!= Null, AppendTo[out, Cell[BoxData[ToBoxes[res, StandardForm]], "Output"]]],
      AppendTo[out, cell]],
    {cell, cl}];
  out];

(* 先写未执行版本（保证即使执行失败也有可读的 notebook），再写执行后的版本 *)
buildNotebook[fileName_String, cells_List] := Module[{nbPath, t0, evaluated},
  nbPath = FileNameJoin[{nbRoot, "notebooks", fileName}];
  Export[nbPath, Notebook[cells, StyleDefinitions -> "Default.nb", WindowSize -> {1100, 900}], "NB"];
  Print["Written (unevaluated): ", nbPath];
  t0 = AbsoluteTime[];
  evaluated = evalCells[cells];
  Export[nbPath, Notebook[evaluated, StyleDefinitions -> "Default.nb", WindowSize -> {1100, 900}], "NB"];
  Print["Evaluated notebook written: ", nbPath, "  (", Round[AbsoluteTime[] - t0, 0.1], " s, ",
    Round[FileByteCount[nbPath]/10.^6, 0.01], " MB, ", Count[evaluated, Cell[_, "Output", ___]], " output cells)"];
  nbPath];
