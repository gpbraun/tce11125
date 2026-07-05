(*==================================================================================================

  EigenProblem.wl

  Gabriel Braun, 2026

  - Problema de autovalor generalizado A v = c B v (Orr-Sommerfeld / Rayleigh).

==================================================================================================*)

BeginPackage["EigenProblem`", {"Chebyshev`"}];

BuildOrrSommerfeld::usage =
  "BuildOrrSommerfeld[U, U2, alpha, Re, n, vw:0] MONTA {A, B} de A v = c B v (Orr-Sommerfeld " <>
  "por Chebyshev, n+1 pontos, dominio [-1, 1]). U, U2 = perfil e U'' como funcoes de y. " <>
  "vw = atravessamento de parede (vw = 0 -> Orr-Sommerfeld classico); BCs v = Dv = 0 ja impostas.";

SolveEigenvalue::usage =
  "SolveEigenvalue[A, B] RETORNA {valores, vetores} via Eigensystem[{A, B}], filtrando espurios " <>
  "(|c| grande) e ordenando por Im decrescente (maior crescimento primeiro).";

MostUnstableEigenvalue::usage =
  "MostUnstableEigenvalue[A, B, alpha] RETORNA o autovalor c com maior Im[alpha c] " <>
  "(modo temporalmente mais instavel).";

Begin["`Private`"];

SolveEigenvalue[a_, b_] := Module[{values, vectors, validPairs, spuriousLimit = 10^6},
  (*
  RESOLVE: ({valores, vetores}) A v = c B v; filtra espurios e ordena por Im decrescente.
  *)
  {values, vectors} = Eigensystem[{N[a], N[b]}];
  validPairs = Select[Transpose[{values, vectors}],
    (NumberQ[First[#]] && Abs[First[#]] < spuriousLimit) &];
  validPairs = SortBy[validPairs, -Im[First[#]] &];
  {First /@ validPairs, Last /@ validPairs}];

MostUnstableEigenvalue[a_, b_, alpha_] := Module[{values},
  (*
  RETORNA: (escalar c) o autovalor com maior Im[alpha c] (modo temporalmente mais instavel).
  *)
  values = First[SolveEigenvalue[a, b]];
  MaximalBy[values, Im[alpha #] &, 1][[1]]];

(* A = L4 - i a Re (U L2 - U''), B = -i a Re L2, com L2 = D2 - a^2, L4 = D4 - 2a^2 D2 + a^4.
   Valida Poiseuille (U = 1 - y^2): Re_c ~ 5772.22, alpha_c ~ 1.0206, c_r ~ 0.264. *)

BuildOrrSommerfeld[u_, u2_, alpha_, re_, n_, vw_: 0] := Module[
  {y, dy, d2, d4, uu, upp, id, l2, l4, aa, bb},
  (*
  MONTA: ({A, B}) o problema de Orr-Sommerfeld A v = c B v por Chebyshev (n+1 pontos).
  - vw = atravessamento (vw = 0 -> Orr-Sommerfeld classico); BCs v = Dv = 0 por ClampBoundaries.
  *)
  {y, dy} = N[ChebyshevDiffMatrix[n]];   (* precisao de maquina; BLAS rapido *)
  d2 = dy . dy;
  d4 = d2 . d2;
  uu = DiagonalMatrix[u /@ y];
  upp = DiagonalMatrix[u2 /@ y];
  id = IdentityMatrix[n + 1];
  l2 = d2 - alpha^2 id;
  l4 = d4 - 2 alpha^2 d2 + alpha^4 id;
  (* throughflow: vw advecta a vorticidade (-Re vw (D^2-a^2) D); vw = 0 -> OS classico *)
  aa = l4 - I alpha re (uu . l2 - upp) - re vw (l2 . dy);
  bb = -I alpha re l2;
  ClampBoundaries[aa, bb, <|"dirichlet" -> {1, n + 1},
    "neumann" -> {{2, 1}, {n, n + 1}}, "Dy" -> dy|>]];

End[];
EndPackage[];
