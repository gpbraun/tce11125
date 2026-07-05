#!/usr/bin/env wolframscript
(*==================================================================================================

  hw6-camada-mistura-absoluta.wls

  Gabriel Braun, 2026

  - Camada de mistura: equacao de Rayleigh por tiro; instabilidade absoluta (sela, R_a).

==================================================================================================*)

(*==================================================================================================

  PRELIMINARES

==================================================================================================*)

$RepoRoot = NestWhile[DirectoryName, $InputFileName,
  ! FileExistsQ[FileNameJoin[{#, "Makefile"}]] &, 1, 20];

Get[FileNameJoin[{$RepoRoot, "core", "Stability.wl"}]];

$Out = FileNameJoin[{$RepoRoot, "hw6-camada-mistura-absoluta", "results"}];

If[! DirectoryQ[$Out], CreateDirectory[$Out]];

(*
RETORNA: (caminho) o caminho de 'name' dentro de results/ do HW.
*)
outPath[name_] := FileNameJoin[{$Out, name}];

ClearAll[y, omega, vv, pp];

(*==================================================================================================

  PERFIL DA CAMADA DE MISTURA E EQUACAO DE RAYLEIGH

==================================================================================================*)

(*
RETORNA: (expressao) o perfil de base U(y) = 1 + R tanh(y) da camada de mistura.
*)
uB[yy_, r_] := 1 + r Tanh[yy];

(*
RETORNA: (expressao) a segunda derivada U''(y) do perfil de base.
*)
u2B[yy_, r_] := -2 r Tanh[yy] Sech[yy]^2;

lDom = 10.;                  (* semidominio de truncamento *)
cSeed = 1 + 0.43 I;          (* c proximo ao autovalor instavel de referencia (semente do tiro) *)
alphaSeed = 0.444;           (* alpha de maior crescimento; inicio da continuacao *)
hVG = 0.02;                  (* passo de diferenca finita de d omega/d alpha (vel. de grupo) *)

(*==================================================================================================

  TIRO: AUTOVALOR TEMPORAL omega(alpha;R) VIA WRONSKIANO = 0

==================================================================================================*)

(* WorkingPrecision -> 16 no FindRoot: o tiro roda no default wpShooting=20; 16 digitos em omega
   bastam e batem com o benchmark/R_a. *)

(*
RESOLVE: (complexo) o autovalor temporal omega(alpha;R) por tiro (Wronskiano=0).
*)
temporalOmega[a_?NumericQ, r_?NumericQ, guess_] := omega /. FindRoot[
  RayleighShooting[uB[#, r] &, u2B[#, r] &, {-lDom, lDom}, {a, omega}] == 0,
  {omega, guess}, WorkingPrecision -> 16];

growthCurveAt[r_] := Module[{acc = {}, seed, om},
  (*
  RETORNA: (lista) a curva de crescimento temporal {alpha, omega_i, omega_r} para um dado R.
  - continuacao em alpha, reusando a semente do passo anterior.
  *)
  seed = alphaSeed cSeed;
  Do[om = temporalOmega[a, r, seed]; AppendTo[acc, {a, Im[om], Re[om]}]; seed = om,
    {a, Join[Range[0.444, 0.96, 0.04], {0.98}]}];
  seed = alphaSeed cSeed;
  Do[om = temporalOmega[a, r, seed]; AppendTo[acc, {a, Im[om], Re[om]}]; seed = om,
    {a, Range[0.40, 0.10, -0.04]}];
  SortBy[acc, First]];

growthR1 = growthCurveAt[1.0];

{alphaMax, omegaIMax} = MaximalBy[growthR1, #[[2]] &][[1, {1, 2}]];
alphaNeutro = a /. FindRoot[Im[temporalOmega[a, 1.0, a (1 + 0.05 I)]], {a, 0.97, 0.9}];
Print["[hw6] temporal R=1: omega_i,max=", omegaIMax, " em alpha=", alphaMax,
  " ; neutro em alpha=", alphaNeutro, "  (alvo: 0.19, 0.44, 1.0)"];

(*==================================================================================================

  AUTOFUNCAO v(y) NO MODO MAIS INSTAVEL (R=1, alpha_max)

==================================================================================================*)

Module[{a = alphaMax, r = 1.0, om, c, sup, inf, vmax, npts = 80},
  om = temporalOmega[a, r, alphaSeed cSeed];
  c = om/a;
  sup = First @ NDSolve[
    {vv'[y] == pp[y], pp'[y] == a^2 vv[y] + u2B[y, r] vv[y]/(uB[y, r] - c),
      vv[lDom] == 1, pp[lDom] == -a},
    {vv, pp}, {y, 0, lDom}, MaxSteps -> 10^6];
  inf = First @ NDSolve[
    {vv'[y] == pp[y], pp'[y] == a^2 vv[y] + u2B[y, r] vv[y]/(uB[y, r] - c),
      vv[-lDom] == 1, pp[-lDom] == a},
    {vv, pp}, {y, -lDom, 0}, MaxSteps -> 10^6];
  vmax = Max[Abs[Table[If[yy >= 0, vv[yy] /. sup, vv[yy] /. inf], {yy, -6, 6, 12/npts}]]];
  ExportData[outPath["autofuncao.dat"],
    Table[{N[yy], Abs[If[yy >= 0, vv[yy] /. sup, vv[yy] /. inf]]/vmax}, {yy, -6, 6, 12/npts}],
    {"y", "v"}]];

(*==================================================================================================

  CRESCIMENTO MAXIMO VS RAZAO DE VELOCIDADES R

==================================================================================================*)

(*
RETORNA: (numero) o maior crescimento temporal omega_i,max sobre alpha para um dado R.
*)
maxGrowthVsR[r_] := Max[Table[Im[temporalOmega[a, r, a cSeed]], {a, 0.3, 0.6, 0.05}]];

rsList = Range[0.6, 2.4, 0.3];
crescR = {#, maxGrowthVsR[#]} & /@ rsList;
ExportData[outPath["crescimento_R.dat"], crescR, {"R", "omegaimax"}];
Print["[hw6] omega_i,max cresce com R: ", crescR[[{1, -1}]]];

(*==================================================================================================

  VELOCIDADE DE GRUPO d omega/d alpha AO LONGO DE alpha REAL (R=1)

==================================================================================================*)

(* Re[d omega/d alpha] ~ 1 (adveccao media): o escoamento e CONVECTIVAMENTE instavel em R=1
   (R < R_a). A instabilidade absoluta exige a sela d omega/d alpha = 0 no plano alpha complexo. *)

groupVelocity[a_] := Module[{om2, om1},
  (*
  CALCULA: (complexo) a velocidade de grupo d omega/d alpha em alpha real (R=1), por dif. central.
  *)
  om2 = temporalOmega[a + hVG, 1.0, (a + hVG) cSeed];
  om1 = temporalOmega[a - hVG, 1.0, (a - hVG) cSeed];
  (om2 - om1)/(2 hVG)];

vgTab = Table[{a, Re[groupVelocity[a]], Im[groupVelocity[a]]}, {a, 0.25, 0.7, 0.05}];
ExportData[outPath["velocidade_grupo.dat"], vgTab, {"alpha", "vgr", "vgi"}];
vgMedia = Mean[vgTab[[All, 2]]];
slopeOmegaR = Mean[crescR[[All, 2]]/crescR[[All, 1]]];   (* inclinacao omega_i,max/R ~ 0.19 *)
Print["[hw6] velocidade de grupo Re[d omega/d alpha] ~ ", vgMedia, " (convectivo: != 0)"];

(*==================================================================================================

  INSTABILIDADE ABSOLUTA: PONTO DE SELA (d omega/d alpha = 0) E RAZAO CRITICA R_a

==================================================================================================*)

(* sela (vel. de grupo nula) rastreada no plano alpha complexo por continuacao em R (Briggs-Bers).
   R_a = R onde Im[omega0] = 0 (convectiva -> absoluta); |dw/da| minimizado numa grade local. *)
hSaddle = 0.008;

groupVelMag[a_?NumericQ, r_, omSeed_] := Module[{om = temporalOmega[a, r, omSeed]},
  (*
  CALCULA: (numero) o modulo |d omega/d alpha| em alpha complexo (residuo da condicao de sela).
  *)
  Quiet @ Abs[
    (temporalOmega[a + hSaddle, r, om] - temporalOmega[a - hSaddle, r, om])/(2 hSaddle)]];

(*
ACHA: (complexo) o alpha que minimiza |d omega/d alpha| numa grade local (candidato a sela).
*)
findSaddle[r_, aSeed_, omSeed_, radius_, nn_] := MinimalBy[
  Flatten[Table[ar + I ai, {ar, Re[aSeed] - radius, Re[aSeed] + radius, 2 radius/nn},
    {ai, Im[aSeed] - radius, Im[aSeed] + radius, 2 radius/nn}], 1],
  Quiet[groupVelMag[#, r, omSeed]] &][[1]];

saddle[r_, aSeed_, omSeed_] := Module[{a1, om1},
  (*
  RETORNA: (lista) a sela em R via grade grosseira -> fina, {alpha0, omega0, residuo |dw/da|}.
  *)
  a1 = findSaddle[r, aSeed, omSeed, 0.05, 5];
  a1 = findSaddle[r, a1, omSeed, 0.015, 5];
  om1 = temporalOmega[a1, r, omSeed];
  {a1, om1, groupVelMag[a1, r, om1]}];

(* Continuacao em R de cima (absoluto) para baixo, semente de omega do passo anterior. *)
saddleTab = Module[{aSeed = 0.34 - 0.45 I, omSeed = 0.42 + 0.21 I, s},
  Reap[Do[
    s = saddle[r, aSeed, omSeed];
    aSeed = s[[1]]; omSeed = s[[2]];
    Sow[{r, Re[s[[1]]], Im[s[[1]]], Re[s[[2]]], Im[s[[2]]], s[[3]]}],
    {r, {2.0, 1.8, 1.6, 1.45, 1.35, 1.30, 1.27, 1.24}}]][[2, 1]]];
ExportData[outPath["saddle.dat"], saddleTab, {"R", "a0r", "a0i", "om0r", "om0i", "dwdaRes"}];

dwdaResMax = Max[saddleTab[[All, 6]]];
absoluteRatio = r /. FindRoot[
  Interpolation[{#[[1]], #[[5]]} & /@ saddleTab, InterpolationOrder -> 2][r] == 0, {r, 1.32}];
Print["[hw6] R_a (Im[omega0]=0, onset absoluto) = ", absoluteRatio, "  (literatura 1.315)"];
Print["[hw6] residuo |dw/da| max nas selas = ", dwdaResMax, " (velocidade de grupo nula)"];

(*==================================================================================================

  MAPA DE COLISAO (RAMOS ESPACIAIS) E CURVAS DE MAXIMA DESCIDA

==================================================================================================*)

(* em R=R_a a sela esta no eixo real de omega: Im[omega(alpha)]=0 da os dois ramos espaciais que
   colidem (pincamento) na sela; maxima descida/subida = Im/Re[dw/da]=0. Tudo de uma grade. *)
rSaddle = absoluteRatio;
{aSaddle, omSaddle} = saddle[rSaddle, 0.26 - 0.48 I, 0.385 + 0.001 I][[{1, 2}]];
aSaddle = findSaddle[rSaddle, aSaddle, omSaddle, 0.004, 8];   (* polimento fino da sela critica *)
omSaddle = temporalOmega[aSaddle, rSaddle, omSaddle];
dwdaResSaddle = groupVelMag[aSaddle, rSaddle, omSaddle];
Print["[hw6] residuo |dw/da| na sela em R_a = ", dwdaResSaddle];

(* Grade omega(alpha) num retangulo estreito em torno de alpha0; semente fixa omSaddle. *)
nGrid = 21;
gridRadius = 0.11;
arGrid = Subdivide[Re[aSaddle] - gridRadius, Re[aSaddle] + gridRadius, nGrid - 1];
aiGrid = Subdivide[Im[aSaddle] - gridRadius, Im[aSaddle] + gridRadius, nGrid - 1];
omegaGrid = Table[temporalOmega[ar + I ai, rSaddle, omSaddle], {ai, aiGrid}, {ar, arGrid}];

(*
RETORNA: (lista) o contorno de nivel 0 de um campo real na grade como poligonais {alpha_r, alpha_i}.
*)
zeroContour[field_, range_] := Cases[
  Normal[ListContourPlot[field, Contours -> {0}, DataRange -> range]], Line[p_] :> p, Infinity];

gridRange = {{First[arGrid], Last[arGrid]}, {First[aiGrid], Last[aiGrid]}};
spatialBranches = zeroContour[Map[Im, omegaGrid, {2}], gridRange];   (* Im[omega]=0: ramos *)

(* d omega/d alpha por diferenca central em alpha_r (interno). *)
darGrid = arGrid[[2]] - arGrid[[1]];
dwdaGrid = Table[(omegaGrid[[i, j + 1]] - omegaGrid[[i, j - 1]])/(2 darGrid),
  {i, nGrid}, {j, 2, nGrid - 1}];
intRange = {{arGrid[[2]], arGrid[[nGrid - 1]]}, {First[aiGrid], Last[aiGrid]}};
maxDescent = zeroContour[Map[Im, dwdaGrid, {2}], intRange];   (* Im[dw/da]=0: maxima descida *)
maxAscent = zeroContour[Map[Re, dwdaGrid, {2}], intRange];   (* Re[dw/da]=0: maxima subida *)

(*
RETORNA: (string) um ponto {ar, ai} formatado em "ar ai" para pgfplots (linha em branco = jump).
*)
fmtPoint[pt_] := StringRiffle[ToString[CForm[#]] & /@ pt, " "];

(*
RETORNA: (string) uma poligonal como pontos formatados, um por linha.
*)
fmtCurve[curve_] := StringRiffle[fmtPoint /@ curve, "\n"];

(*
EXPORTA: (arquivo) as poligonais para 'file', separadas por linha em branco (empty line = jump).
*)
exportCurves[file_, curves_] := Export[file,
  StringRiffle[Prepend[fmtCurve /@ curves, "ar ai"], "\n\n"], "Text"];

exportCurves[outPath["colisao.dat"], spatialBranches];
exportCurves[outPath["maxdescida.dat"], maxDescent];
exportCurves[outPath["maxsubida.dat"], maxAscent];
Print["[hw6] colisao: ", Length[spatialBranches], " ramos espaciais; maxima descida/subida: ",
  Length[maxDescent], "/", Length[maxAscent], " curva(s); sela alpha0=", aSaddle];

(*==================================================================================================

  MAPA DE COLISAO PARA VARIOS R: ANTES (R<R_a), EM (R_a) E APOS (R>R_a)

==================================================================================================*)

(* mesmo Im[omega(alpha)]=0, centrado na sela de cada R (de saddleTab): em R<R_a os ramos estao
   separados, colidem em R_a (pincamento) e reconectam em R>R_a. Janela maior (fora de R_a a sela
   fica em Im[omega0] != 0, ramos afastados dela). *)
gridRadiusMulti = 0.16;

spatialBranchesAt[r_, aCenter_, omSeed_] := Module[{arG, aiG, grid, range},
  (*
  RETORNA: (lista) os ramos espaciais Im[omega(alpha)]=0 numa janela centrada em aCenter, para R.
  *)
  arG = Subdivide[Re[aCenter] - gridRadiusMulti, Re[aCenter] + gridRadiusMulti, nGrid - 1];
  aiG = Subdivide[Im[aCenter] - gridRadiusMulti, Im[aCenter] + gridRadiusMulti, nGrid - 1];
  grid = Table[temporalOmega[ar + I ai, r, omSeed], {ai, aiG}, {ar, arG}];
  range = {{First[arG], Last[arG]}, {First[aiG], Last[aiG]}};
  zeroContour[Map[Im, grid, {2}], range]];

saddleRowAt[r_] := Module[{row = SelectFirst[saddleTab, Abs[#[[1]] - r] < 0.01 &]},
  (*
  RETORNA: (lista) {alpha0, omega0} da sela tabelada em saddleTab no R mais proximo do pedido.
  *)
  {row[[2]] + I row[[3]], row[[4]] + I row[[5]]}];

rBefore = 1.30;
rAfter = 1.35;
{aBefore, omBefore} = saddleRowAt[rBefore];
{aAfter, omAfter}   = saddleRowAt[rAfter];
exportCurves[outPath["colisao_antes.dat"],  spatialBranchesAt[rBefore, aBefore, omBefore]];
exportCurves[outPath["colisao_depois.dat"], spatialBranchesAt[rAfter,  aAfter,  omAfter]];
Print["[hw6] colisao multi-R: antes R=", rBefore, " (Im omega0<0), apos R=", rAfter,
  " (Im omega0>0)"];

(*==================================================================================================

  MACROS + CSV

==================================================================================================*)

macros = <|
  "alphaMax" -> ToString[NumberForm[alphaMax, {3, 2}]],
  "omegaIMax" -> ToString[NumberForm[omegaIMax, {3, 2}]],
  "alphaNeutro" -> ToString[NumberForm[alphaNeutro, {3, 2}]],
  "vgMedia" -> ToString[NumberForm[vgMedia, {3, 2}]],
  (* "0{,}19" *)
  "slopeOmegaR" -> StringReplace[ToString[NumberForm[slopeOmegaR, {3, 2}]], "." -> "{,}"],
  "RaCrit" -> StringReplace[ToString[NumberForm[absoluteRatio, {4, 3}]], "." -> "{,}"],  (* R_a *)
  "raNum" -> ToString[NumberForm[absoluteRatio, {4, 3}]],   (* mesmo R_a com ponto *)
  "selaAr" -> ToString[NumberForm[Re[aSaddle], {4, 3}]],     (* Re[alpha0] da sela *)
  "selaAi" -> ToString[NumberForm[Im[aSaddle], {4, 3}]],     (* Im[alpha0] da sela em R_a *)
  "rAntes" -> StringReplace[ToString[NumberForm[rBefore, {3, 2}]], "." -> "{,}"],  (* R<R_a *)
  "rDepois" -> StringReplace[ToString[NumberForm[rAfter, {3, 2}]], "." -> "{,}"],   (* R>R_a *)
  "dwdaResSela" -> Module[{e = Floor[Log10[dwdaResSaddle]]},   (* "x.y\times 10^{-n}" *)
    ToString[Round[dwdaResSaddle/10^e, 0.1]] <> "\\times 10^{" <> ToString[e] <> "}"],
  "eqRayleigh" -> ToTeX[HoldForm[(U - c) (v'' - \[Alpha]^2 v) - U'' v == 0]]
|>;
ExportMacros[outPath["hw6-macros.tex"], macros];

ExportTable[outPath["criticos.csv"], {
  {"omegaIMax", N[omegaIMax]}, {"alphaMax", N[alphaMax]}, {"alphaNeutro", N[alphaNeutro]},
  {"razaoAbsoluta", N[absoluteRatio]}}];

Print["[hw6] ok"];
Quit[0];
