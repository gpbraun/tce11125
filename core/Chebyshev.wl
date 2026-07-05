(*==================================================================================================

  Chebyshev.wl

  Gabriel Braun, 2026

  - Matrizes de diferenciacao espectral de Chebyshev (colocacao Gauss-Lobatto).

==================================================================================================*)

BeginPackage["Chebyshev`"];

CGLPoints::usage =
  "CGLPoints[n] RETORNA os n+1 pontos de Gauss-Lobatto-Chebyshev em [-1, 1].";

ChebyshevDiffMatrix::usage =
  "ChebyshevDiffMatrix[n] RETORNA {pontos, D} de colocacao de Chebyshev; D2 = D.D.";

MapDomain::usage =
  "MapDomain[pts, D, {a, b}] REESCALA os pontos e a matriz D de [-1, 1] para [a, b].";

ClampBoundaries::usage =
  "ClampBoundaries[A, B, bcs] IMPOE as BCs em A v = c B v por troca de linhas (metodo tau). " <>
  "bcs = <|\"dirichlet\" -> {i..}, \"neumann\" -> {{lin, p}..}, \"Dy\" -> matriz de 1a derivada|>.";

Begin["`Private`"];

(*
RETORNA: (lista) os n+1 pontos de Gauss-Lobatto-Chebyshev em [-1, 1].
*)
CGLPoints[n_Integer] := Table[Cos[Pi k/n], {k, 0, n}];

ChebyshevDiffMatrix[n_Integer] := Module[{nodes, c, matrix},
  (*
  MONTA: ({pontos, D}) a matriz de diferenciacao de Chebyshev (colocacao Gauss-Lobatto).
  - nos avaliados em precisao 30 para estabilidade da formula; D2 = D.D.
  *)
  nodes = N[CGLPoints[n], 30];
  c = Table[If[k == 0 || k == n, 2, 1] (-1)^k, {k, 0, n}];
  matrix = Table[
    Which[
      i == j == 0, (2 n^2 + 1)/6,
      i == j == n, -(2 n^2 + 1)/6,
      i == j,      -nodes[[i + 1]]/(2 (1 - nodes[[i + 1]]^2)),
      True,        (c[[i + 1]]/c[[j + 1]])/(nodes[[i + 1]] - nodes[[j + 1]])],
    {i, 0, n}, {j, 0, n}];
  {nodes, matrix}];

MapDomain[pts_, dmat_, {a_, b_}] := Module[{s = (b - a)/2},
  (*
  REESCALA: ({pontos, D}) os pontos e a matriz D do dominio [-1, 1] para [a, b].
  - x in [-1,1] -> a + (x + 1)(b - a)/2; a derivada escala por 1/s, com s = (b - a)/2.
  *)
  {a + (pts + 1) s, dmat/s}];

ClampBoundaries[a_, b_, bcs_Association] := Module[{n = Length[a], aa = a, bb = b, zero, dy},
  (*
  IMPOE: ({A, B}) as BCs em A v = c B v por substituicao de linhas (metodo tau).
  - as linhas trocadas em B ficam nulas -> autovalor de cada BC vai ao infinito (espurio).
  *)
  zero = ConstantArray[0, n];
  dy = Lookup[bcs, "Dy", None];
  Do[aa[[i]] = UnitVector[n, i]; bb[[i]] = zero, {i, Lookup[bcs, "dirichlet", {}]}];
  Do[aa[[pair[[1]]]] = dy[[pair[[2]]]]; bb[[pair[[1]]]] = zero,
    {pair, Lookup[bcs, "neumann", {}]}];
  {aa, bb}];

End[];
EndPackage[];
