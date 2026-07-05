#!/usr/bin/env wolframscript
(*==================================================================================================

  hw5-couette-von-mises.wls

  Gabriel Braun, 2026

  - Orr-Sommerfeld espectral (Chebyshev): estabilidade do Couette de von Mises e parede permeavel.

==================================================================================================*)

(*==================================================================================================

  PRELIMINARES

==================================================================================================*)

$RepoRoot = NestWhile[DirectoryName, $InputFileName,
  ! FileExistsQ[FileNameJoin[{#, "Makefile"}]] &, 1, 20];
Get[FileNameJoin[{$RepoRoot, "core", "Stability.wl"}]];
$Out = FileNameJoin[{$RepoRoot, "hw5-couette-von-mises", "results"}];
If[! DirectoryQ[$Out], CreateDirectory[$Out]];

(*
RETORNA: (caminho) o caminho de 'name' dentro de results/ do HW.
*)
outPath[name_] := FileNameJoin[{$Out, name}];

(*
RETORNA: (complexo) o autovalor c (= omega/alpha) temporalmente mais instavel de Orr-Sommerfeld.
- guarda ?NumericQ: so avalia numericamente (evita FindRoot tentar Eigensystem simbolico).
*)
leadingC[u_, u2_, al_?NumericQ, re_?NumericQ, n_, vw_: 0] :=
  MostUnstableEigenvalue[Sequence @@ BuildOrrSommerfeld[u, u2, al, re, n, vw], al];

(*==================================================================================================

  VALIDACAO: ESCOAMENTO DE POISEUILLE

==================================================================================================*)

(* U = 1 - y^2, U'' = -2. Ponto critico: minimo de Re na curva marginal Im[c]=0. *)

(*
RETORNA: (numero) o perfil de Poiseuille U(y) = 1 - y^2.
*)
uPois[y_] := 1 - y^2;

(*
RETORNA: (numero) a segunda derivada U''(y) = -2 do perfil de Poiseuille.
*)
u2Pois[y_] := -2;

nOS = 80;

(*
RETORNA: (numero) a taxa de crescimento Im[c] do modo lider de Poiseuille em (Re, alpha).
*)
poiseuilleGrowth[re_?NumericQ, al_?NumericQ] := Im[leadingC[uPois, u2Pois, al, re, nOS]];

(*
RETORNA: (numero) a curva marginal Re(alpha): menor Re com Im[c]=0.
- ?NumericQ para o FindMinimum/FindRoot externos.
*)
marginalRe[al_?NumericQ] := re /. FindRoot[poiseuilleGrowth[re, al] == 0, {re, 5700, 6000}];

(* ponto critico = minimo de Re(alpha); FindMinimum direto e mais preciso que ajuste parabolico. *)
{reC, alphaSol} = FindMinimum[marginalRe[al], {al, 1.0206}];
alphaC = al /. alphaSol;
cR = Re[leadingC[uPois, u2Pois, alphaC, reC, nOS]];

Print["[hw5] Poiseuille: Re_c=", reC, " alpha_c=", alphaC, " c_r=", cR];

(* espectro + autofuncao de Orr-Sommerfeld no ponto critico *)
{osValues, osVectors} = SolveEigenvalue[Sequence @@
  BuildOrrSommerfeld[uPois, u2Pois, alphaC, reC, nOS]];
spectrum = Select[osValues, (-1 < Im[#] < 0.05 && 0 < Re[#] < 1) &];
ExportData[outPath["espectro_poiseuille.dat"],
  {Re[#], Im[#]} & /@ spectrum, {"cr", "ci"}];

(* autofuncao v(y) do modo marginal (autovetor lider), normalizada pelo pico; exporta Re/Im/|v|. *)
yGrid = First[N[ChebyshevDiffMatrix[nOS]]];
vMode = First[osVectors];                                  (* lider: ordenado por -Im[c] *)
vMode = vMode/vMode[[First[Ordering[Abs[vMode], -1]]]];    (* pico -> 1 (real) *)
ExportData[outPath["autofuncao.dat"],
  SortBy[Transpose[{yGrid, Re[vMode], Im[vMode], Abs[vMode]}], First],
  {"y", "vr", "vi", "vabs"}];

(*
RETORNA: (numero) o Re_c estimado com N modos de Chebyshev (convergencia espectral).
- Quiet: em N sub-resolvido o cruzamento Im[c]=0 e mal definido e o FindRoot nao converge.
*)
reCofN[n_?NumericQ] := re /.
  Quiet @ FindRoot[Im[leadingC[uPois, u2Pois, alphaC, re, n]] == 0, {re, 5700, 6000}];
nsRec = {24, 32, 40, 48, 60, 80, 100};
reCref = reCofN[120];                                      (* referencia: malha mais fina *)
ExportData[outPath["convergencia_rec.dat"],
  {#, Abs[reCofN[#] - reCref]} & /@ nsRec, {"N", "erro"}];
Print["[hw5] convergencia Re_c(N): erro(N=24)=", Abs[reCofN[24] - reCref],
  " -> erro(N=100)=", Abs[reCofN[100] - reCref]];

(*==================================================================================================

  COUETTE DE VON MISES (vw=0): ESTAVEL PARA TODO RE

==================================================================================================*)

(*
RETORNA: (numero) o perfil de Couette de von Mises U(y) = y.
*)
uCou[y_] := y;

(*
RETORNA: (numero) a segunda derivada U''(y) = 0 do perfil de Couette.
*)
u2Cou[y_] := 0;

(*
RETORNA: (numero) o crescimento maximo Im[c] varrendo alpha em [0.2, 1.4] para (Re, vw) dados.
*)
maxGrowth[u_, u2_, re_, n_, vw_] :=
  Max[Table[Im[leadingC[u, u2, al, re, n, vw]], {al, 0.2, 1.4, 0.15}]];

resCouette = Range[1000, 16000, 3000];
nSweep = 60;
couetteData = {#, maxGrowth[uCou, u2Cou, #, nSweep, 0]} & /@ resCouette;
couetteStable = AllTrue[couetteData, Last[#] < 0 &];

Print["[hw5] Couette vw=0 estavel para todo Re? ", couetteStable,
  " (max crescimento = ", Max[Last /@ couetteData], ")"];

(*==================================================================================================

  ESTADO-BASE PERMEAVEL (vw != 0) E SUA ESTABILIDADE

==================================================================================================*)

(* U'' = Re vw U' (atravessamento constante). Solucao: U = A + B e^{gamma y}, gamma = Re vw,
   com U(+-1) = +-1. Forma numericamente estavel (sem exponenciais grandes): *)

(*
RETORNA: (numero) o estado-base permeavel U(y) para gamma = Re vw (forma fechada estavel).
*)
uBase[y_, g_] := If[g == 0, y, 1 + 2 (Exp[g (y - 1)] - 1)/(1 - Exp[-2 g])];

(*
RETORNA: (numero) a segunda derivada U''(y) do estado-base permeavel para gamma = Re vw.
*)
u2Base[y_, g_] := If[g == 0, 0, 2 g^2 Exp[g (y - 1)]/(1 - Exp[-2 g])];

(* estabilidade permeavel: crescimento maximo vs Re para um vw representativo *)
vwRep = 1/200;                                             (* vw = 0.005 (gamma=Re*vw moderado) *)
permData = Table[{re, maxGrowth[
    uBase[#, re vwRep] &, u2Base[#, re vwRep] &, re, nSweep, vwRep]}, {re, resCouette}];
permStable = AllTrue[permData, Last[#] < 0 &];

Print["[hw5] Permeavel vw=", N[vwRep], " estavel no range? ", permStable];

ExportData[outPath["couette_growth.dat"],
  MapThread[{#1[[1]], #1[[2]], #2[[2]]} &, {couetteData, permData}],
  {"Re", "couette", "permeavel"}];

(*==================================================================================================

  ATRAVESSAMENTO DESESTABILIZA O COUETTE

==================================================================================================*)

(* em Re alto o atravessamento DESESTABILIZA: surge um Re_c finito (~1e5), ao contrario do Couette
   puro. R_T = vw Re; reproduz-se R_c(R_T) vs benchmark (modos viajantes, c_r ~ 0.70). *)

cRefTF = 0.70;                         (* velocidade de fase do modo fisico viajante (benchmark) *)
nBisectTF = 17;                        (* bisseccao em Re: ~Re_c/2^17 de precisao *)

(*
RETORNA: (inteiro) os pontos de Chebyshev por R_T (resolve a camada cisalhante junto a parede).
*)
nByRT[rt_] := Clip[Round[7 rt + 80], {120, 160}];

cNearTF[rt_, al_, re_, n_] := Module[{vals},
  (*
  RETORNA: (c) o autovalor mais proximo de cRefTF (modo fisico viajante; evita espurios).
  *)
  vals = First[SolveEigenvalue[Sequence @@
    BuildOrrSommerfeld[uBase[#, rt] &, u2Base[#, rt] &, al, re, n, rt/re]]];
  MinimalBy[vals, Abs[# - cRefTF] &, 1][[1]]];

reMarginalTF[rt_, al_, lo0_, hi0_] := Module[{lo = lo0, hi = hi0, n = nByRT[rt], mid},
  (*
  RESOLVE: (Re) o Reynolds marginal (Im[c]=0) por bisseccao no bracket [lo, hi], rastreando o modo.
  *)
  Do[mid = (lo + hi)/2;
    If[Im[cNearTF[rt, al, mid, n]] > 0, hi = mid, lo = mid],
    {nBisectTF}];
  (lo + hi)/2];

(* valores de referencia do benchmark de atravessamento: {R_T, Re_c, alpha_c} *)
refTab = {{4, 194187., 0.4309}, {5, 167239., 0.6821}, {10, 273588., 1.5503},
          {15, 407950., 2.3319}, {20, 543793., 3.1093}};

(* nosso Re_c no alpha_c do benchmark (bracket +-16%): reproducao independente do Orr-Sommerfeld *)
throughflowTab =
  {#[[1]], reMarginalTF[#[[1]], #[[3]], 0.84 #[[2]], 1.16 #[[2]]], #[[3]], #[[2]]} & /@
    refTab;
ExportData[outPath["throughflow_rc.dat"],
  {#[[1]], #[[2]], #[[4]]} & /@ throughflowTab, {"RT", "Rc", "RcRef"}];

rcTF5 = throughflowTab[[2, 2]];                           (* nosso Re_c em R_T=5 (benchmark) *)
tfMaxErr = Max[Abs[(#[[2]] - #[[4]])/#[[4]]] & /@ throughflowTab];
Print["[hw5] throughflow R_c(R_T) nosso x referencia: ",
  {#[[1]], Round[#[[2]]], Round[#[[4]]]} & /@ throughflowTab];
Print["[hw5] erro relativo max vs referencia = ", tfMaxErr];

(*==================================================================================================

  BONUS: ORDEM DE ACURACIA (CHEBYSHEV X DIF. CENTRAL 2a X 4a)

==================================================================================================*)

(* Funcao-teste suave e sua derivada; erro maximo da 1a derivada vs N de pontos. *)

(*
RETORNA: (numero) a funcao-teste suave f(y) = exp(sin(2y)).
*)
testFn[y_] := Exp[Sin[2 y]];

(*
RETORNA: (numero) a derivada exata f'(y) = 2 cos(2y) exp(sin(2y)).
*)
testFnD[y_] := 2 Cos[2 y] Exp[Sin[2 y]];

chebError[n_] := Module[{yp, d, f, fp},
  (*
  RETORNA: (numero) o erro maximo da 1a derivada por Chebyshev com n pontos.
  *)
  {yp, d} = N[ChebyshevDiffMatrix[n]];           (* precisao de maquina: piso ~1e-13 (plotavel) *)
  f = testFn /@ yp;
  fp = testFnD /@ yp;
  Max[Abs[d . f - fp]]];

fd2Error[n_] := Module[{h = 2./n, ys, f, fp},
  (*
  RETORNA: (numero) o erro maximo da 1a derivada por diferenca central de 2a ordem (n+1 pontos).
  *)
  ys = Table[-1. + 2. i/n, {i, 0, n}];
  f = testFn /@ ys;
  fp = testFnD /@ ys;
  Max[Abs[Table[(f[[j + 1]] - f[[j - 1]])/(2 h), {j, 2, n}] - fp[[2 ;; n]]]]];

fd4Error[n_] := Module[{h = 2./n, ys, f, fp},
  (*
  RETORNA: (numero) o erro maximo da 1a derivada por diferenca central de 4a ordem (n+1 pontos).
  *)
  ys = Table[-1. + 2. i/n, {i, 0, n}];
  f = testFn /@ ys;
  fp = testFnD /@ ys;
  Max[Abs[Table[(-f[[j + 2]] + 8 f[[j + 1]] - 8 f[[j - 1]] + f[[j - 2]])/(12 h),
    {j, 3, n - 1}] - fp[[3 ;; n - 1]]]]];

nsConv = {8, 12, 16, 24, 32, 48, 64, 96};
convData = {#, chebError[#], fd2Error[#], fd4Error[#]} & /@ nsConv;
ExportData[outPath["convergencia.dat"], convData, {"N", "cheb", "fd2", "fd4"}];

(* ajuste das ordens (inclinacao em log-log) das diferencas finitas *)

(*
AJUSTA: (numero) a inclinacao log-log (ordem de acuracia) da coluna 'col' de convData.
*)
fitOrder[col_] := lb /. FindFit[
  {Log[#[[1]]], Log[#[[col]]]} & /@ Select[convData, #[[1]] >= 16 &],
  la + lb lx, {la, lb}, lx];

fd2Order = fitOrder[3];
fd4Order = fitOrder[4];

Print["[hw5] ordem FD2 = ", fd2Order, " ; ordem FD4 = ", fd4Order];

(*==================================================================================================

  MACROS (CURVAS ANALITICAS + ESCALARES + EQUACOES)

==================================================================================================*)

macros = <|
  (* perfis base permeaveis (forma fechada) para varios gamma = Re vw *)
  "baseGa" -> "x",                                        (* gamma=0: Couette *)
  "baseGb" -> ToPgfplots[uBase[yy, 5], yy],
  "baseGc" -> ToPgfplots[uBase[yy, 15], yy],
  "baseGd" -> ToPgfplots[uBase[yy, 40], yy],
  (* escalares de aceite (arredondados p/ o texto) *)
  "ReC" -> ToString[NumberForm[reC, {6, 1}]],        (* "5772.2" (sem ruido de float) *)
  "alphaCval"-> ToString[NumberForm[alphaC, {5, 4}]],     (* "1.0206" *)
  "cRval" -> ToString[NumberForm[cR, {4, 3}]],         (* "0.264" *)
  (* nomes de macro LaTeX nao podem ter digitos -> "dois"/"quatro" *)
  "ordemFDdois" -> Round[fd2Order, 0.01],
  "ordemFDquatro" -> Round[fd4Order, 0.01],
  "vwRep" -> N[vwRep],
  (* atravessamento: nosso Re_c em R_T=5 e o erro relativo vs benchmark *)
  "rcTFcinco" -> ToString[Round[rcTF5]],                (* ~167000, inteiro limpo *)
  "tfErr" -> ToString[NumberForm[100 tfMaxErr, {3, 2}]],   (* sem o sinal de % *)
  (* equacoes de display (TeXForm) *)
  "eqOS" -> ToTeX[HoldForm[(\[ScriptCapitalD]^2 - \[Alpha]^2)^2 v ==
      I \[Alpha] Re ((U - c) (\[ScriptCapitalD]^2 - \[Alpha]^2) - U'') v]],
  "eqBase" -> ToTeX[HoldForm[U[y] == A + B Exp[\[Gamma] y]]]
|>;
ExportMacros[outPath["hw5-macros.tex"], macros];

(*==================================================================================================

  VALORES DE ACEITE -> CSV

==================================================================================================*)

ExportTable[outPath["criticos.csv"], {
  {"ReC_Poiseuille", N[reC]}, {"alphaC", N[alphaC]}, {"cR", N[cR]},
  {"couetteEstavel", Boole[couetteStable]},
  {"RcThroughflowRT5", N[rcTF5]},
  {"ordemFD2", N[fd2Order]}, {"ordemFD4", N[fd4Order]}}];

Print["[hw5] ok"];
Quit[0];
