(*==================================================================================================

  Symbolic.wl

  Gabriel Braun, 2026

  - Separacao de ordens em epsilon (estado-base e linear) da expansao em perturbacao.

==================================================================================================*)

BeginPackage["Symbolic`"];

BaseAssumptions::usage =
  "BaseAssumptions e o conjunto base de Assumptions (Exp[_] > 0); estenda por problema.";

BaseOrder::usage =
  "BaseOrder[eqs, eps] RETORNA a ordem 0 em eps (estado-base): Coefficient[#, eps, 0] & /@ eqs.";

LinearOrder::usage =
  "LinearOrder[eqs, eps, dist] RETORNA a ordem 1 em eps (linear), ja Collected em dist.";

Begin["`Private`"];

(* Cada problema substitui campo -> base + eps dist, separa as ordens em eps (abaixo) e aplica o
   resto (modo normal, dispersao, marginal, critico) inline (Series/Simplify/Solve). *)

(* Hipoteses base; cada problema estende com as suas (parametros em Reals etc.). *)
BaseAssumptions = {Exp[_] > 0};

(*
SEPARA: (lista de eqs) a ordem 0 em eps (estado-base): Coefficient[#, eps, 0].
*)
BaseOrder[eqs_, eps_] :=
  Coefficient[#, eps, 0] & /@ Flatten[{eqs}];

(*
SEPARA: (lista de eqs) a ordem 1 em eps (linear), ja Collected em dist.
*)
LinearOrder[eqs_, eps_, dist_] :=
  Collect[Coefficient[#, eps, 1] & /@ Flatten[{eqs}], dist, Simplify];

End[];
EndPackage[];
