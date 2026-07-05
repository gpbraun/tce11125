#!/usr/bin/env wolframscript
(*==================================================================================================

  hw3-local-vs-global.wls

  Gabriel Braun, 2026

  - Burgers modificada: relacao de dispersao local, ponto de sela e convergencia global (DNS).

==================================================================================================*)

(*==================================================================================================

  PRELIMINARES

==================================================================================================*)

$RepoRoot = NestWhile[DirectoryName, $InputFileName,
  ! FileExistsQ[FileNameJoin[{#, "Makefile"}]] &, 1, 20];
Get[FileNameJoin[{$RepoRoot, "core", "Stability.wl"}]];
$Out = FileNameJoin[{$RepoRoot, "hw3-local-vs-global", "results"}];
If[! DirectoryQ[$Out], CreateDirectory[$Out]];

(*
RETORNA: (caminho) o caminho de 'name' dentro de results/ do HW.
*)
outPath[name_] := FileNameJoin[{$Out, name}];

ClearAll[k, x];

reV = 4.;                              (* Re fixo -> R_c local (absoluto) = Re/4 = 1 *)
amplitudeIC = 0.005;                   (* amplitude da gaussiana de perturbacao na c.i. *)
icCenterFraction = 1/3;                (* centro da gaussiana a 1/3 do dominio *)
initialWindowFraction = 0.6;           (* janela assintotica da taxa: de 0.6 tf a tf *)
stableFactor = 0.7;                    (* R = 0.7 R_c (subcritico) na DNS representativa *)
unstableFactor = 1.3;                  (* R = 1.3 R_c (supercritico) na DNS representativa *)
t0ForE0 = 0.001;                       (* t inicial de referencia para E0 *)

(*
RETORNA: (Function u0(x)) a c.i.: estado-base 1 + A x mais uma gaussiana de pequena amplitude.
*)
perturbedIC[a_, lL_] := Function[xx, 1 + a xx + amplitudeIC Exp[-(xx - icCenterFraction lL)^2]];

(*==================================================================================================

  LOCAL (A=0, f=1): RELACAO DE DISPERSAO E PONTO DE SELA

==================================================================================================*)

(* Linearizando u = 1 + u': d_t u' = (1/Re) d_xx u' - d_x u' + R u'. Modo u' ~ e^{i k x + sigma t}:
   sigma(k) = R - k^2/Re - i k. Sela (instab. absoluta): d sigma/d k = 0. *)

(*
RETORNA: (sigma complexo) a relacao de dispersao local sigma(k) = R - k^2/Re - i k.
*)
dispersion[kk_, r_] := r - kk^2/reV - I kk;

k0 = k /. Solve[D[dispersion[k, r], k] == 0, k][[1]];  (* k0 = -i Re/2 *)
saddleSigma = Simplify[dispersion[k0, r]];             (* saddleSigma = R - Re/4 *)
rcLocal = reV/4;                                       (* onset absoluto: saddleSigma=0 *)
Print["[hw3] local: k0=", k0, " sigma0=", saddleSigma, " ; R_c absoluto = Re/4 = ", rcLocal];

dispTab = Table[{kk, rcLocal - kk^2/reV, -kk}, {kk, -3, 3, 0.1}];
ExportData[outPath["dispersao.dat"], dispTab, {"k", "sigmar", "sigmai"}];

(*==================================================================================================

  PLANO COMPLEXO DE k: SELA E MAXIMA DESCIDA/SUBIDA (INSTABILIDADE ABSOLUTA)

==================================================================================================*)

(* sigma(k) analitico: sela exata em k0 = -i Re/2. Im[k]=-Re/2 e maxima descida, Re[k]=0 maxima
   subida; contornos Re[sigma]=const sao hiperboles (retrato de sela). *)
k0Re = 0;                              (* sela em (0, -Re/2) = (0, -2) *)
k0Im = -reV/2;

(*
RETORNA: (lista) o contorno de nivel 0 de um campo real na grade, como poligonais {kr, ki}.
*)
zeroContour[field_, range_] := Cases[
  Normal[ListContourPlot[field, Contours -> {0}, DataRange -> range]], Line[p_] :> p, Infinity];

(*
RETORNA: (string) um ponto {kr, ki} formatado "kr ki" para pgfplots.
*)
fmtPoint[pt_] := StringRiffle[ToString[CForm[#]] & /@ pt, " "];

(*
EXPORTA: (arquivo) poligonais para 'file', separadas por linha em branco.
- pgfplots: linha vazia = salto entre poligonais.
*)
exportCurves[file_, curves_] := Export[file,
  StringRiffle[Prepend[(StringRiffle[fmtPoint /@ #, "\n"] &) /@ curves, "kr ki"], "\n\n"],
  "Text"];

kBox = 2.4;                            (* semilargura da janela no plano k *)
nK = 41;
krGrid = Subdivide[-kBox, kBox, nK - 1];
kiGrid = Subdivide[k0Im - kBox, k0Im + kBox, nK - 1];
kRange = {{-kBox, kBox}, {k0Im - kBox, k0Im + kBox}};

(*
RETORNA: (matriz) Re[sigma(k)] - c na grade de k complexo, em R = R_c.
*)
reSigmaField[c_] := Table[Re[dispersion[kr + I ki, rcLocal]] - c, {ki, kiGrid}, {kr, krGrid}];

isoLevels = {-0.4, 0.4};               (* iso-crescimento abaixo/acima de sigma0 = 0 *)
isoCurves = Flatten[zeroContour[reSigmaField[#], kRange] & /@ isoLevels, 1];
exportCurves[outPath["plano_k_iso.dat"], isoCurves];

descida = Table[{kr, k0Im}, {kr, -kBox, kBox, 2 kBox/40}];               (* Im[k] = -Re/2 *)
subida = Table[{k0Re, ki}, {ki, k0Im - kBox, k0Im + kBox, 2 kBox/40}];   (* Re[k] = 0 *)
exportCurves[outPath["plano_k_descida.dat"], {descida}];
exportCurves[outPath["plano_k_subida.dat"], {subida}];
Print["[hw3] plano k: sela k0=", k0, " ; ", Length[isoCurves], " contornos iso-crescimento"];

(*==================================================================================================

  GLOBAL (DNS): TAXA DE CRESCIMENTO DA ENERGIA E ONSET GLOBAL

==================================================================================================*)

energyBlowupLimit = 10.^3;             (* energia acima disto => blow-up / instabilidade forte *)

(*
RETORNA: (inteiro) o numero de pontos espaciais do metodo das linhas para o dominio L.
*)
dnsPoints[lL_] := Round[6 lL];

energyRate[r_?NumericQ, a_?NumericQ, lL_?NumericQ, tf_] := Module[{ic, sol, e1, e2},
  (*
  CALCULA: (taxa real) a taxa de crescimento assintotica da energia (> 0 => globalmente instavel).
  *)
  ic = perturbedIC[a, lL];
  sol = Quiet @ Check[SimulateBurgers[{reV, r, a}, {lL, dnsPoints[lL]}, {ic, tf}], $Failed];
  If[sol === $Failed, 1.,             (* blow-up forte => instavel *)
    e1 = EnergyNorm[sol, {a, lL}, initialWindowFraction tf];
    e2 = EnergyNorm[sol, {a, lL}, tf];
    If[! NumericQ[e2] || e2 > energyBlowupLimit, 1.,
      Log[e2/e1]/((1 - initialWindowFraction) tf)]]];

(* Onset global por bisseccao no sinal da taxa, com bracket COMUM amplo (independe de Re/4). *)
globalBracket = {0.7, 5.0};
nBisectGlobal = 9;

globalRc[a_, lL_, tf_] := Module[{lo = globalBracket[[1]], hi = globalBracket[[2]], mid},
  (*
  CALCULA: (R critico) o onset global por bisseccao no sinal da taxa de energia.
  *)
  Do[
    mid = (lo + hi)/2;
    If[energyRate[mid, a, lL, tf] > 0, hi = mid, lo = mid],
    {nBisectGlobal}];
  (lo + hi)/2];

(* {A, L, tf}: A->0 com L crescente e tf ~ 1.6 L (varredura ate o regime assintotico) *)
cases = {{0.30, 10., 16.}, {0.18, 15., 25.}, {0.10, 22., 36.}, {0.06, 32., 52.}};
convTab = {#[[1]], globalRc[#[[1]], #[[2]], #[[3]]]} & /@ cases;
ExportData[outPath["convergencia.dat"], convTab, {"A", "Rc"}];
Print["[hw3] R_c global (A, R_c) -> Re/4=", rcLocal, " quando A->0, L->inf:"];
Print["      ", convTab];

(*==================================================================================================

  DNS REPRESENTATIVA: ENERGIA E(t)/E0 ABAIXO E ACIMA DO ONSET

==================================================================================================*)

aDNS = cases[[2, 1]];                  (* A do caso representativo da figura E(t) *)

Module[{a = aDNS, lL = cases[[2, 2]], tf = cases[[2, 3]], rc, ts, energyRatio},
  rc = convTab[[2, 2]];
  ts = Range[0, tf, tf/60];
  energyRatio[r_] := Module[{ic, sol, e0},
    (* RETORNA: (lista) a razao E(t)/E0 amostrada em ts, para o R fornecido. *)
    ic = perturbedIC[a, lL];
    sol = SimulateBurgers[{reV, r, a}, {lL, dnsPoints[lL]}, {ic, tf}];
    e0 = EnergyNorm[sol, {a, lL}, t0ForE0];
    (EnergyNorm[sol, {a, lL}, #]/e0) & /@ ts];
  ExportData[outPath["energia.dat"],
    Transpose[{ts, energyRatio[stableFactor rc], energyRatio[unstableFactor rc]}],
    {"t", "estavel", "instavel"}]];

(*==================================================================================================

  MACROS + CSV

==================================================================================================*)

macros = <|
  "ReVal" -> ToString[Round[reV]],                       (* inteiro limpo "4" *)
  "RcLocal" -> ToString[NumberForm[rcLocal, {2, 1}]],
  "Adns" -> StringReplace[ToString[NumberForm[aDNS, {2, 2}]], "." -> "{,}"],   (* A da DNS *)
  "tfDNS" -> ToString[Round[cases[[2, 3]]]],             (* tf do caso da figura E(t) *)
  "eqSigma" -> ToTeX[HoldForm[\[Sigma][k] == R - k^2/Re - I k]],
  "eqSaddle" -> ToTeX[HoldForm[Subscript[\[Sigma], 0] == R - Re/4]]
|>;
ExportMacros[outPath["hw3-macros.tex"], macros];
ExportTable[outPath["criticos.csv"], {
  {"RcLocal", N[rcLocal]},
  {"RcGlobalMin", N[Last[convTab][[2]]]},               (* menor A: mais perto de Re/4 *)
  {"k0im", N[-reV/2]}}];

Print["[hw3] ok"];
Quit[0];
