(*==================================================================================================

  Continuation.wl

  Gabriel Braun, 2026

  - Bifurcacoes estacionarias (autovalor nulo) de sistemas dinamicos.

==================================================================================================*)

BeginPackage["Continuation`"];

StationaryBifurcations::usage =
  "StationaryBifurcations[f, {x, p}] RETORNA os pontos onde f == 0 e D[f, x] == 0 (autovalor " <>
  "nulo), como lista de <|tipo, p, x|>; classifica forquilha (x = 0) vs sela-no (x != 0).";

Begin["`Private`"];

StationaryBifurcations[f_, {x_, p_}] := Module[{solutions, classify},
  (*
  RETORNA: (lista de <|tipo, p, x|>) os pontos onde f == 0 e D[f, x] == 0 (autovalor nulo).
  - classifica forquilha (x = 0) vs sela-no (x != 0).
  *)
  solutions = Solve[{f == 0, D[f, x] == 0}, {x, p}, Reals];
  classify[s_] := Module[{xv = x /. s, pv = p /. s},
    (*
    CLASSIFICA: (<|tipo, p, x|>) cada solucao em forquilha (x = 0) ou sela-no (x != 0).
    *)
    <|"tipo" -> If[PossibleZeroQ[xv], "forquilha", "sela-no"], "p" -> pv, "x" -> xv|>];
  classify /@ solutions];

End[];
EndPackage[];
