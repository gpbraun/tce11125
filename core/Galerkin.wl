(*==================================================================================================

  Galerkin.wl

  Gabriel Braun, 2026

  - Galerkin espectral em funcoes de Chandrasekhar para conveccao termica.

==================================================================================================*)

BeginPackage["Galerkin`"];

ChandrasekharFunctions::usage =
  "ChandrasekharFunctions[n] RETORNA {C, lambda} com as n autofuncoes PARES de Chandrasekhar " <>
  "C_m(z) = cosh(lam z)/cosh(lam/2) - cos(lam z)/cos(lam/2), lam = raizes de " <>
  "tanh(lam/2) + tan(lam/2) = 0, que satisfazem C = C' = 0 em z = +-1/2 (BCs rigidas).";

GalerkinMatrix::usage =
  "GalerkinMatrix[op, baseI, baseJ, {z, a, b}] (ou GalerkinMatrix[op, base, {z, a, b}]) MONTA a " <>
  "matriz de produtos internos M[i, j] = Integral baseI_i op[baseJ_j] dz (NIntegrate). " <>
  "base = expressoes em z; op = funcao pura expr -> expr (o operador).";

GalerkinEigenvalue::usage =
  "GalerkinEigenvalue[mProd, mAcopl, k] RETORNA o menor numero de Rayleigh positivo do problema " <>
  "acoplado marginal de Rayleigh-Benard (P A = -Ra k^2 (Q.E^-1.R) A).";

NtConvergence::usage =
  "NtConvergence[f, {ntMin, ntMax}] RETORNA {Nt, f[Nt]} para Nt de ntMin a ntMax.";

Begin["`Private`"];

(*==================================================================================================

  CONVERGENCIA NO NUMERO DE TERMOS

==================================================================================================*)

(*
RETORNA: (lista de pares) {Nt, f[Nt]} para Nt de ntMin a ntMax (convergencia da base).
*)
NtConvergence[f_, {ntMin_, ntMax_}] := Table[{nt, f[nt]}, {nt, ntMin, ntMax}];

(*==================================================================================================

  FUNCOES DE CHANDRASEKHAR

==================================================================================================*)

(* Autofuncoes pares de C'''' = lambda^4 C com C = C' = 0 em z = +-1/2:
   C_m = cosh(lam z)/cosh(lam/2)-cos(lam z)/cos(lam/2), lam raizes de tanh(lam/2)+tan(lam/2)=0. *)

ChandrasekharFunctions[n_Integer] := Module[{lambdas},
  (*
  GERA: ({C, lambda}) as n autofuncoes PARES de Chandrasekhar (BCs rigidas C = C' = 0 em z = +-1/2).
  - C = lista de funcoes puras; lambda = lista de autovalores (raizes de tanh + tan = 0).
  *)
  lambdas = Table[
    lam /. FindRoot[Tan[lam/2] + Tanh[lam/2] == 0, {lam, (2 m - 1/2) Pi}],
    {m, n}];
  {(With[{l = #}, Function[z, Cosh[l z]/Cosh[l/2] - Cos[l z]/Cos[l/2]]]) & /@ lambdas, lambdas}];

(*==================================================================================================

  PRODUTOS INTERNOS (PROJECAO ESPECTRAL)

==================================================================================================*)

(* Projecao de Galerkin: M[i, j] = Integrate[psi_i op[psi_j], {z, a, b}] -> problema algebrico. *)

(*
MONTA: (matriz) os produtos internos M[i, j] = Integral baseI_i op[baseJ_j] dz por NIntegrate.
- base = expressoes em z; op = funcao pura expr -> expr (o operador).
*)
GalerkinMatrix[op_, baseI_List, baseJ_List, {z_, a_, b_}] :=
  Table[NIntegrate[baseI[[i]] op[baseJ[[j]]], {z, a, b}],
    {i, Length[baseI]}, {j, Length[baseJ]}];

GalerkinMatrix[op_, base_List, {z_, a_, b_}] := GalerkinMatrix[op, base, base, {z, a, b}];

(*==================================================================================================

  AUTOVALOR (NUMERO DE RAYLEIGH MARGINAL)

==================================================================================================*)

(* Marginal (omega = 0): o determinante da RA(k); minimiza em k e converge em Nt -> RA_c, k_c. *)

(*
CALCULA: (escalar) o menor numero de Rayleigh positivo do problema marginal de Rayleigh-Benard.
- autovalor generalizado de {mProd, mAcopl}, com P A = -Ra k^2 (Q.E^-1.R) A.
*)
GalerkinEigenvalue[mProd_, mAcopl_, k_] :=
  Min[Select[Re[-Eigenvalues[{mProd, mAcopl}]/k^2], # > 0 &]];

End[];
EndPackage[];
