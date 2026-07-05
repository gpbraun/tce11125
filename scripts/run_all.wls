#!/usr/bin/env wolframscript
(*==================================================================================================

  run_all.wls

  Gabriel Braun, 2026

  - Regenera todos os homeworks (HW1..HW6) em ordem; aborta no primeiro que falhar.

==================================================================================================*)

$RepoRoot = DirectoryName[$InputFileName, 2];

hws = {"hw1-bifurcacao-subcritica", "hw2-modal-vs-naomodal", "hw3-local-vs-global",
       "hw4-benard-marangoni", "hw5-couette-von-mises", "hw6-camada-mistura-absoluta"};

Do[
  script = FileNameJoin[{$RepoRoot, hw, "src", hw <> ".wls"}];
  Print["\n===== ", hw, " ====="];
  code = Run["wolframscript -file " <> script];
  If[code =!= 0, Print["FALHA em ", hw, " (codigo ", code, ")"]; Quit[1]],
  {hw, hws}];

Print["\nTodos os HWs concluidos."]; Quit[0];
