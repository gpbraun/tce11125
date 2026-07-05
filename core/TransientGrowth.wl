(*==================================================================================================

  TransientGrowth.wl

  Gabriel Braun, 2026

  - Crescimento otimo nao-modal G(t) na norma de energia.

==================================================================================================*)

BeginPackage["TransientGrowth`"];

OptimalGrowth::usage =
  "OptimalGrowth[A, t, M] RETORNA G(t) = ||M^(1/2) e^(tA) M^(-1/2)||_2^2 " <>
  "(norma de energia M; M = I por padrao).";

GrowthCurve::usage =
  "GrowthCurve[A, {t0, t1, dt}, M] RETORNA a tabela {t, G(t)}.";

Gmax::usage =
  "Gmax[A, {t0, t1, dt}, M] RETORNA {Gmax, tOtimo} (maximo de G e quando ocorre).";

Begin["`Private`"];

(*
RETORNA: (matriz R) o fator de Cholesky da norma de energia (M = ConjugateTranspose[R].R).
*)
energyFactor[m_] := CholeskyDecomposition[N[m]];

OptimalGrowth[a_, t_, m_: Automatic] := Module[{n, root, operator},
  (*
  CALCULA: (escalar G(t)) o maior valor singular de R.e^{tA}.R^{-1}, ao quadrado.
  - norma de energia M; M = I por padrao.
  *)
  n = Length[a];
  root = If[m === Automatic, IdentityMatrix[n], energyFactor[m]];
  operator = root . MatrixExp[t N[a]] . Inverse[root];
  First[SingularValueList[operator]]^2];

(*
RETORNA: (tabela {t, G(t)}) a curva de crescimento amostrada de t0 a t1 com passo dt.
*)
GrowthCurve[a_, {t0_, t1_, dt_}, m_: Automatic] :=
  Table[{t, OptimalGrowth[a, t, m]}, {t, t0, t1, dt}];

Gmax[a_, {t0_, t1_, dt_}, m_: Automatic] := Module[{curve, best},
  (*
  RETORNA: ({Gmax, tOtimo}) o maximo da curva de crescimento e quando ocorre.
  *)
  curve = GrowthCurve[a, {t0, t1, dt}, m];
  best = MaximalBy[curve, Last, 1][[1]];
  {Last[best], First[best]}];

End[];
EndPackage[];
