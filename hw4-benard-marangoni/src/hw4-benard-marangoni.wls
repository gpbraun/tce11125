#!/usr/bin/env wolframscript
(*==================================================================================================

  hw4-benard-marangoni.wls

  Gabriel Braun, 2026

  - Efeito do empuxo (Ra) sobre o Marangoni critico Ma_c.
  - Solucao analitica (determinante 6x6) com verificacao espectral (Chebyshev) e Galerkin.

==================================================================================================*)

(*==================================================================================================

  PRELIMINARES

==================================================================================================*)

$RepoRoot = NestWhile[DirectoryName, $InputFileName,
  ! FileExistsQ[FileNameJoin[{#, "Makefile"}]] &, 1, 20];
Get[FileNameJoin[{$RepoRoot, "core", "Stability.wl"}]];

$Out = FileNameJoin[{$RepoRoot, "hw4-benard-marangoni", "results"}];
If[! DirectoryQ[$Out], CreateDirectory[$Out]];

(*
RETORNA: (caminho) o caminho de 'name' dentro de results/ do HW.
*)
outPath[name_] := FileNameJoin[{$Out, name}];

ClearAll[z, mu, ma, zz, aa];

nChebyshev = 28;        (* resolucao da verificacao espectral (colocacao de Chebyshev) *)

(* Precisao: caminho analitico (marginalMa/criticalMa) em MachinePrecision; a verificacao
   espectral (chebMa) usa 30 digitos (problema rigido). *)

(*==================================================================================================

  EDO UNICA + SOLUCAO GERAL ANALITICA

==================================================================================================*)

(* Marginal (sigma=0): elimina w -> EDO unica (D^2-k^2)^3 theta = -Ra k^2 theta.
   theta = Sum c_i e^{lam_i z}, (lam^2-k^2)^3 = -Ra k^2; Ra=0: triplas -> base z^j e^{+-k z}. *)

(*
RETORNA: (lista) as 6 funcoes-base da solucao geral de theta(z) para dados Ra e k.
*)
basisFns[ra_?NumericQ, k_?NumericQ] := If[ra == 0,
  {Exp[k z], z Exp[k z], z^2 Exp[k z], Exp[-k z], z Exp[-k z], z^2 Exp[-k z]},
  Module[{mus},
    mus = mu /. NSolve[mu^3 == -ra k^2, mu];
    Exp[# z] & /@ Flatten[{Sqrt[k^2 + #], -Sqrt[k^2 + #]} & /@ mus]]];

bmMatrix[ra_?NumericQ, k_?NumericQ, bi_?NumericQ, m_] := Module[{base, lop, row},
  (*
  MONTA: (matriz 6x6) as 6 BCs aplicadas a base; Det = 0 -> relacao de dispersao.
  - z=0 parede rigida (theta=0, w=0, Dw=0); z=1 interface (w=0, Marangoni, Biot).
  *)
  base = basisFns[ra, k];
  lop[f_] := D[f, {z, 2}] - k^2 f;
  row[f_] := {f /. z -> 0, lop[f] /. z -> 0, D[lop[f], z] /. z -> 0,
    lop[f] /. z -> 1, (D[lop[f], {z, 2}] - k^2 m f) /. z -> 1, (D[f, z] + bi f) /. z -> 1};
  Transpose[row /@ base]];

(*==================================================================================================

  RELACAO DE DISPERSAO: Det = 0 (LINEAR EM Ma) -> Ma(k)

==================================================================================================*)

(*
RESOLVE: (Ma) o Marangoni marginal Ma(k) que zera o determinante (linear em Ma).
*)
marginalMa[ra_?NumericQ, k_?NumericQ, bi_?NumericQ] :=
  Re[ma /. Solve[Det[bmMatrix[ra, k, bi, ma]] == 0, ma][[1]]];

criticalMa[ra_?NumericQ, bi_?NumericQ] := Module[{r},
  (*
  CALCULA: ({Ma_c, k_c}) o Marangoni critico e o numero de onda otimo, minimizando Ma(k) em k.
  *)
  r = NMinimize[{marginalMa[ra, k, bi], 1.0 < k < 3.5}, k];
  {r[[1]], k /. r[[2]]}];

(*==================================================================================================

  VERIFICACAO ESPECTRAL INDEPENDENTE (COLOCACAO DE CHEBYSHEV)

==================================================================================================*)

(* Discretiza a EDO unica em z in [0,1] e impoe as 6 BCs por troca de linhas; Ma linear -> Ma(k). *)

chebMa[ra0_?NumericQ, k0_?NumericQ, bi0_?NumericQ, nn_: nChebyshev] := Module[
  {ra = SetPrecision[ra0, 30], k = SetPrecision[k0, 30], bi = SetPrecision[bi0, 30],
   pts, dd, id, l2, abulk, e1, eN, detAt},
  (*
  CALCULA: (Ma) o Marangoni marginal Ma(k) por colocacao de Chebyshev (verificacao independente).
  - problema espectral rigido: 30 digitos -> Det estavel, sem aviso de mau condicionamento.
  *)
  {pts, dd} = MapDomain[Sequence @@ ChebyshevDiffMatrix[nn], {0, 1}];
  id = IdentityMatrix[nn + 1];
  l2 = dd . dd - k^2 id;
  abulk = l2 . l2 . l2 + ra k^2 id;
  e1 = UnitVector[nn + 1, 1];
  eN = UnitVector[nn + 1, nn + 1];
  detAt[m_] := Module[{a = abulk},
    a[[1]] = l2[[1]]; a[[2]] = (dd . dd . l2)[[1]] - k^2 m e1; a[[3]] = dd[[1]] + bi e1;
    a[[nn + 1]] = eN; a[[nn]] = l2[[nn + 1]]; a[[nn - 1]] = (dd . l2)[[nn + 1]];
    Det[a]];
  -detAt[0]/(detAt[1] - detAt[0])];

(*==================================================================================================

  VALIDACAO + VARREDURA Ma_c(Ra), k_c(Ra) (Bi=0)

==================================================================================================*)

{maC0, kC0} = criticalMa[0, 0];
Print["[hw4] marginal (Ra=0,Bi=0): Ma_c=", maC0, " k_c=", kC0, "  (alvo 79.6, 1.99)"];

crossError = Max[Table[Abs[marginalMa[ra, k, 0] - chebMa[ra, k, 0]]/Abs[marginalMa[ra, k, 0]],
  {ra, {0, 300, 600}}, {k, {1.5, 2.0, 2.5}}]];
Print["[hw4] cross-check analitico x Chebyshev: erro relativo max = ", crossError];

rasCurve = Range[0, 600, 75];
curve = Table[Flatten[{ra, criticalMa[ra, 0]}], {ra, rasCurve}];   (* {Ra, Ma_c, k_c} *)
ExportData[outPath["ma_c_vs_ra.dat"], curve, {"Ra", "Mac", "kc"}];

(* fronteira Ma_c(Ra) ate Ma_c=0 (empuxo puro, Bi=0); compara com Ra/Ra_c+Ma/Ma_c=1.
   Ra_c por bisseccao (criticalMa embute NMinimize, nao-suave -> FindRoot falha). *)
raC0 = Module[{lo = 250., hi = 850., mid},
  Do[mid = (lo + hi)/2;
    If[First[criticalMa[mid, 0]] > 0, lo = mid, hi = mid],
    {22}];
  (lo + hi)/2];
Print["[hw4] Ra_c (Ma=0, empuxo puro desta configuracao) = ", raC0];
rasBoundary = Append[Range[0., 0.92 raC0, 0.92 raC0/13], 0.985 raC0];
boundaryTab = Table[{ra, First[criticalMa[ra, 0]], maC0 (1 - ra/raC0)}, {ra, rasBoundary}];
ExportData[outPath["fronteira.dat"], boundaryTab, {"Ra", "Mac", "MacNield"}];

(* Ma_c rigoroso (minimizado em k) em Ra=500 *)
maC500 = First[criticalMa[500, 0]];
Print["[hw4] Ma_c decresce: Ma_c(0)=", maC0, " > Ma_c(500)=", maC500];

(* curvas marginais Ma(k) para varios Ra (uma figura) *)
ksMarg = Range[1.3, 3.0, 0.1];
margTab = Table[
  Flatten[{k, marginalMa[0, k, 0], marginalMa[300, k, 0], marginalMa[600, k, 0]}],
  {k, ksMarg}];
ExportData[outPath["marginal.dat"], margTab, {"k", "Ra0", "Ra300", "Ra600"}];

(* mapa Det(k,Ma) no plano (k,Ma) (Ra=0), normalizado por coluna a [-1,1]; o contorno-zero e a
   curva marginal Ma(k). Grade k-maior (Ma interno) para heatmap pgfplots. *)
nKMap = 35;
nMaMap = 35;
kMap = Subdivide[1.3, 3.0, nKMap - 1];
maMap = Subdivide[5., 160., nMaMap - 1];
detGrid = Table[Det[bmMatrix[0, k, 0, m]], {k, kMap}, {m, maMap}];
detNorm = Table[detGrid[[i, j]]/Max[Abs[detGrid[[i]]]],
  {i, nKMap}, {j, nMaMap}];
ExportData[outPath["disp_mapa.dat"],
  Flatten[Table[{kMap[[i]], maMap[[j]], detNorm[[i, j]]}, {i, nKMap}, {j, nMaMap}], 1],
  {"k", "Ma", "g"}];

(* autofuncoes no ponto critico marginal (vetor nulo do determinante) *)
Module[{m, c, base, th, w, npts = 60},
  m = N[bmMatrix[0, kC0, 0, maC0]];
  c = NullSpace[m][[1]];
  base = basisFns[0, kC0];
  th = c . base;
  w = -(D[th, {z, 2}] - kC0^2 th);
  th = th/Max[Abs[Table[th, {z, 0, 1, 1/npts}]]];               (* normaliza max|theta|=1 *)
  w = w/Max[Abs[Table[w, {z, 0, 1, 1/npts}]]];
  ExportData[outPath["autofuncoes.dat"],
    Table[{N[zz], Re[th /. z -> zz], Re[w /. z -> zz]}, {zz, 0, 1, 1/npts}],
    {"z", "theta", "w"}]];

(*==================================================================================================

  VERIFICACAO CRUZADA POR GALERKIN DE CHANDRASEKHAR

==================================================================================================*)

(* limite Ma=0 = Rayleigh-Benard: Galerkin de Chandrasekhar reproduz Ra_c~1707.76 (validacao
   independente). Acopla W (Chandrasekhar) e theta (cossenos); integrais k-indep. pre-computadas. *)

raGalerkinCrit[nt_] := Module[{cfuncs, lambdas, cs, ss, g1, g2, qq, rr, raAt},
  (*
  CALCULA: (Ra_c) o Rayleigh critico rigido-rigido por Galerkin de Chandrasekhar com nt termos.
  *)
  {cfuncs, lambdas} = ChandrasekharFunctions[nt];
  cs = #[zz] & /@ cfuncs;                                  (* C_m(z) como expressoes *)
  ss = Table[Cos[(2 p - 1) Pi zz], {p, nt}];              (* theta=0 em z=+-1/2 *)
  (* integrais a-independentes (uma vez): G1=<C_i,cosh_j>, G2=<C_i,cos_j>, Q=<C,S>, R=<S,C> *)
  g1 = Table[
    NIntegrate[cs[[i]] Cosh[lambdas[[j]] zz]/Cosh[lambdas[[j]]/2], {zz, -1/2, 1/2}],
    {i, nt}, {j, nt}];
  g2 = Table[
    NIntegrate[cs[[i]] Cos[lambdas[[j]] zz]/Cos[lambdas[[j]]/2], {zz, -1/2, 1/2}],
    {i, nt}, {j, nt}];
  qq = GalerkinMatrix[Identity, cs, ss, {zz, -1/2, 1/2}];
  rr = GalerkinMatrix[Identity, ss, cs, {zz, -1/2, 1/2}];
  raAt[a_?NumericQ] := Module[{pp, ee},
    (* RETORNA: (Ra) o autovalor de Rayleigh no numero de onda a (P = <C,(D^2-a^2)^2 C>). *)
    pp = Table[
      (lambdas[[j]]^2 - a^2)^2 g1[[i, j]] - (lambdas[[j]]^2 + a^2)^2 g2[[i, j]],
      {i, nt}, {j, nt}];
    ee = DiagonalMatrix[Table[-((2 p - 1)^2 Pi^2 + a^2)/2, {p, nt}]];   (* <S,(D^2-a^2)S> *)
    GalerkinEigenvalue[pp, qq . Inverse[ee] . rr, a]];
  First[NMinimize[{raAt[aa], 2.5 < aa < 4}, aa]]];        (* minimiza Ra(k) em k=aa *)

galerkinConv = NtConvergence[raGalerkinCrit, {1, 4}];     (* {Nt, Ra_c(Nt)} *)
raGalerkin = Last[galerkinConv][[2]];
ExportData[outPath["galerkin.dat"], galerkinConv, {"Nt", "Rac"}];
Print["[hw4] Galerkin RB rigido-rigido: Ra_c(Nt)=", galerkinConv[[All, 2]], " -> ", raGalerkin,
  " (alvo 1707.76)"];

(*==================================================================================================

  MACROS + CSV

==================================================================================================*)

macros = <|
  "MaC0" -> ToString[NumberForm[maC0, {4, 1}]],          (* "79.6" *)
  "MaCquinhentos" -> ToString[NumberForm[maC500, {3, 1}]],   (* "21.4": Ma_c em Ra=500 *)
  "kC0" -> ToString[NumberForm[kC0, {3, 2}]],           (* "1.99" *)
  "raCzero" -> ToString[NumberForm[raC0, {5, 1}]],       (* "669.0": Ra_c em Ma=0, empuxo puro *)
  "crossErro" -> Module[{e = Floor[Log10[crossError]]},   (* "9.1\times 10^{-7}" *)
    ToString[Round[crossError/10^e, 0.1]] <> "\\times 10^{" <> ToString[e] <> "}"],
  "raGalerkin" -> ToString[NumberForm[raGalerkin, {5, 1}]],   (* "1707.8" *)
  "eqODE" -> ToTeX[HoldForm[(\[ScriptCapitalD]^2 - k^2)^3 \[Theta] == -Ra k^2 \[Theta]]],
  "eqChar" -> ToTeX[HoldForm[(\[Lambda]^2 - k^2)^3 == -Ra k^2]],
  "eqDisp" -> ToTeX[HoldForm[\[ScriptCapitalD][Ma, Ra, k] == 0]]
|>;
ExportMacros[outPath["hw4-macros.tex"], macros];
ExportTable[outPath["criticos.csv"], {
  {"MaC_Ra0", N[maC0]}, {"kC_Ra0", N[kC0]}, {"MaC_Ra500", N[maC500]},
  {"RaC_Ma0", N[raC0]}, {"RaC_galerkin", N[raGalerkin]}}];

Print["[hw4] ok"];
Quit[0];
