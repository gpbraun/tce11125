(*==================================================================================================

  Stability.wl

  Gabriel Braun, 2026

  - Umbrella: carrega toda a biblioteca na ordem de dependencia (ponto de entrada unico).

==================================================================================================*)

$CoreDir = DirectoryName[$InputFileName];

Scan[Get[FileNameJoin[{$CoreDir, #}]] &,
  {"Symbolic.wl", "Chebyshev.wl", "EigenProblem.wl", "Galerkin.wl",
   "Shooting.wl", "DNS.wl", "TransientGrowth.wl", "Continuation.wl", "Report.wl"}];

Print["[core] Stability carregado."];
