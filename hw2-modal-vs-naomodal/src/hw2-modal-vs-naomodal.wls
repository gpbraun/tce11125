#!/usr/bin/env wolframscript
(*==================================================================================================

  hw2-modal-vs-naomodal.wls

  Gabriel Braun, 2026

  - Nao-normalidade e crescimento transiente de um modelo linear de 4 EDOs.

==================================================================================================*)

(*==================================================================================================

  PRELIMINARES

==================================================================================================*)

$RepoRoot = NestWhile[DirectoryName, $InputFileName,
  ! FileExistsQ[FileNameJoin[{#, "Makefile"}]] &, 1, 20];
Get[FileNameJoin[{$RepoRoot, "core", "Stability.wl"}]];

$Out = FileNameJoin[{$RepoRoot, "hw2-modal-vs-naomodal", "results"}];
If[! DirectoryQ[$Out], CreateDirectory[$Out]];

(*
RETORNA: (caminho) o caminho de 'name' dentro de results/ do HW.
*)
outPath[name_] := FileNameJoin[{$Out, name}];

(*==================================================================================================

  MODELO: CAMPO NAO-LINEAR E OPERADOR LINEARIZADO

==================================================================================================*)

(*
RETORNA: (vetor) o campo de velocidades do sistema dinamico (4 EDOs, gamma = delta = 1).
*)
field[{x_, y_, z_, w_}, r_] := {
  -x/r + y (1 - w) - z^2,
  -y/r + z^2,
  -z/r + z (x - y),
  -w/r + x y};

(*
MONTA: (matriz) o Jacobiano no estado trivial u_s = 0 (bloco de Jordan nao-normal em (x, y)).
*)
linearMatrix[r_] := {
  {-1/r, 1, 0, 0},
  {0, -1/r, 0, 0},
  {0, 0, -1/r, 0},
  {0, 0, 0, -1/r}};

(*==================================================================================================

  ANALISE MODAL: AUTOVALORES E NAO-NORMALIDADE

==================================================================================================*)

(*
RETORNA: (lista) os autovalores do operador linearizado.
- coincidem em -1/R (reais, negativos) => estabilidade assintotica para R > 0.
*)
modalSpectrum[r_] := Eigenvalues[N[linearMatrix[r]]];

rCheck = 50;
maxReEigenvalue = Max[Re[modalSpectrum[rCheck]]];
symmetric = SameQ[linearMatrix[rCheck], Transpose[linearMatrix[rCheck]]];
nonNormal = ! symmetric;
Print["[hw2] autovalores(R=50) = ", modalSpectrum[rCheck], " ; nao-normal? ", nonNormal];

(*==================================================================================================

  PSEUDOESPECTRO: A ASSINATURA GEOMETRICA DA NAO-NORMALIDADE

==================================================================================================*)

(* eps-pseudoespectro {z : sigma_min(z I - A) <= eps}: no bloco de Jordan nao-normal ele cruza
   Re[z] = 0 (semiplano direito) e explica o crescimento transiente (criterio de Kreiss). *)

rPseudo = 50;                          (* mesmo R do espectro modal acima *)
aPseudo = N[linearMatrix[rPseudo]];

(*
RETORNA: (real) o menor valor singular de z I - A (= 1/||(z I - A)^-1||; norma do resolvente).
*)
sigmaMin[zr_, zi_] := Last[SingularValueList[(zr + I zi) IdentityMatrix[4] - aPseudo]];

(*
RETORNA: (lista) os contornos de nivel 'lv' do campo na janela, como poligonais {zr, zi}.
*)
psContour[field_, lv_, range_] := Cases[
  Normal[ListContourPlot[field, Contours -> {lv}, DataRange -> range]],
  Line[p_] :> p, Infinity];

(*
EXPORTA: (arquivo) poligonais para 'file' (multi-curva; linha em branco = salto) para pgfplots.
*)
psExport[file_, curves_] := Export[file,
  StringRiffle[Prepend[
    (StringRiffle[(StringRiffle[ToString[CForm[#]] & /@ #, " "] &) /@ #, "\n"] &) /@ curves,
    "zr zi"], "\n\n"], "Text"];

psBox = 0.42;
nPs = 81;
psRange = {{-psBox, psBox}, {-psBox, psBox}};
psGrid = Subdivide[-psBox, psBox, nPs - 1];
psField = Table[sigmaMin[zr, zi], {zi, psGrid}, {zr, psGrid}];
psLevels = {0.03, 0.06, 0.12, 0.2};
Do[psExport[outPath["pseudo-" <> ToString[i] <> ".dat"],
    psContour[psField, psLevels[[i]], psRange]],
  {i, Length[psLevels]}];
ExportData[outPath["pseudo_autovalor.dat"], {{-1./rPseudo, 0.}}, {"zr", "zi"}];
Print["[hw2] pseudoespectro: niveis ", psLevels, " ; autovalor (quadruplo) em z=", -1./rPseudo];

(*==================================================================================================

  ANALISE NAO-MODAL: CRESCIMENTO TRANSIENTE G(t) E Gmax(R)

==================================================================================================*)

(* Norma de energia M = I (as variaveis sao as proprias amplitudes do modelo). *)

(* G(t) para alguns R: uma curva numerica por R. *)
rsCurve = {25, 50, 100, 200};
Scan[ExportData[outPath["gt-" <> ToString[#] <> ".dat"],
    GrowthCurve[linearMatrix[#], {0, 6 #, #/200.}], {"t", "G"}] &, rsCurve];

(* Gmax(R): maximo de G(t) varrendo R (tempo otimo ~ R). *)
rsGmax = Range[20, 220, 10];
gmaxData = {#, First[Gmax[linearMatrix[#], {0, 6 #, #/200.}]]} & /@ rsGmax;
ExportData[outPath["gmax.dat"], gmaxData, {"R", "Gmax"}];

(* Ajuste Gmax = cG R^pG (espera-se pG ~ 2, herdado do bloco de Jordan). *)
gmaxFitParams = FindFit[Log /@ N[gmaxData], cg + pg lr, {cg, pg}, lr];
expGmax = pg /. gmaxFitParams;
coefGmax = Exp[cg /. gmaxFitParams];
Print["[hw2] Gmax ~ ", coefGmax, " R^", expGmax];

(*==================================================================================================

  LIMIAR DE TRANSICAO eps_c(R) = a R^(-b) (BIFURCACAO SUBCRITICA)

==================================================================================================*)

(* perturba na direcao de maior crescimento (eixo y) + semente em z (plano z=0 invariante):
   a amplitude ~eps R torna (x-y) > 1/R e dispara a transicao ao estado nao-trivial. *)
seed = 1/20;
direction = Normalize[{0, 1, seed, 0}];

blowupLimit = 10.^6;   (* norma acima disto => escape/transicao (guarda de blow-up) *)
transitionLimit = 0.1;     (* norma final acima disto => transitou ao estado nao-trivial *)
nBisect = 28;      (* 2^-28 ~ 4e-9 de precisao relativa no limiar *)

finalNorm[r_, eps_] := Module[{x, y, z, w, sol, escaped = False, tf = 40 r, ic, xf, endTime},
  (*
  CALCULA: (escalar) a norma final em t grande, com guarda de blow-up.
  - ~1 se transita, ~0 se relamina.
  *)
  ic = eps direction;
  sol = First @ NDSolve[{
      x'[t] == -x[t]/r + y[t] (1 - w[t]) - z[t]^2,
      y'[t] == -y[t]/r + z[t]^2,
      z'[t] == -z[t]/r + z[t] (x[t] - y[t]),
      w'[t] == -w[t]/r + x[t] y[t],
      x[0] == ic[[1]], y[0] == ic[[2]], z[0] == ic[[3]], w[0] == ic[[4]],
      WhenEvent[x[t]^2 + y[t]^2 + z[t]^2 + w[t]^2 > blowupLimit,
        escaped = True; "StopIntegration"]},
    {x, y, z, w}, {t, 0, tf}, MaxSteps -> 10^6];
  xf = x /. sol;
  endTime = xf["Domain"][[1, 2]];
  If[escaped, blowupLimit, Norm[Through[{x, y, z, w}[endTime]] /. sol]]];

(*
TESTA: (booleano) se a trajetoria transitou ao estado nao-trivial.
- verdadeiro quando a norma final supera o limiar de transicao.
*)
transitions[r_, eps_] := finalNorm[r, eps] > transitionLimit;

criticalAmplitude[r_] := Module[{grid, pos, lo, hi, mid},
  (*
  CALCULA: (escalar) eps_c = borda INFERIOR da banda de transicao (menor amplitude que transita).
  - localiza a banda numa grade log e refina por bisseccao geometrica.
  *)
  grid = 10.^Range[-5, 0, 1/4];
  pos = SelectFirst[Range[Length[grid]], transitions[r, grid[[#]]] &, Length[grid]];
  {lo, hi} = {grid[[Max[pos - 1, 1]]], grid[[pos]]};
  (* bisseccao geometrica: atualizacao in-place de lo/hi a cada passo *)
  Do[mid = Sqrt[lo hi]; If[transitions[r, mid], hi = mid, lo = mid], {nBisect}];
  Sqrt[lo hi]];

rsThreshold = {25, 35, 50, 70, 100, 140};
thresholdData = {#, criticalAmplitude[#]} & /@ rsThreshold;
ExportData[outPath["limiar.dat"], thresholdData, {"R", "epsc"}];

(* Ajuste eps_c = a R^(-b) (reta em log-log; espera-se b ~ 2). *)
thresholdFit = FindFit[Log /@ N[thresholdData], la - lb lr, {la, lb}, lr];
exponentB = lb /. thresholdFit;
coefA = Exp[la /. thresholdFit];
Print["[hw2] eps_c ~ ", coefA, " R^(-", exponentB, ")"];

(*==================================================================================================

  DIAGRAMA DE BIFURCACAO SUBCRITICA (NORMA FINAL VS eps, EM R FIXO)

==================================================================================================*)

(* varre eps atraves de eps_c(R): abaixo relamina (~0), acima transita (O(1)). O SALTO em eps_c
   e a assinatura da bifurcacao subcritica (histerese, sem ramo intermediario). *)
rBif = 50;
epscBif = (Cases[thresholdData, {rBif, e_} :> e])[[1]];   (* eps_c em R=50, ja calculado acima *)
bifEpsGrid = epscBif 10.^Range[-1., 1., 0.08];            (* de 0.1 eps_c a 10 eps_c *)
bifData = {#, Min[finalNorm[rBif, #], 2.]} & /@ bifEpsGrid;   (* satura O(1); guarda anti-escape *)
ExportData[outPath["bifurcacao.dat"], bifData, {"eps", "norma"}];
Print["[hw2] bifurcacao R=", rBif, ": norma ", bifData[[1, 2]], " -> ", bifData[[-1, 2]],
  " (salto em eps_c=", epscBif, ")"];

(*==================================================================================================

  MACROS (CURVAS ANALITICAS + ESCALARES + EQUACOES)

==================================================================================================*)

(* rr = variavel-R simbolica so para ToPgfplots (vira 'x' no pgfplots). *)
macros = <|
  "espectroLambda" -> ToPgfplots[-1/rr, rr],
  "gmaxFit" -> ToPgfplots[coefGmax rr^expGmax, rr],
  "limiarFit" -> ToPgfplots[coefA rr^(-exponentB), rr],
  (* escalares arredondados para o texto (a curva do ajuste usa precisao plena acima) *)
  "expoenteB" -> Round[exponentB, 0.01],
  "coefA" -> Round[coefA, 0.01],
  "expGmax" -> ToString[Round[expGmax]],   (* inteiro limpo p/ "R^2" *)
  "coefGmax" -> Round[coefGmax, 0.001],
  "rBif" -> ToString[rBif],                               (* R do diagrama *)
  "epscBif" -> ToString[CForm[N[epscBif]]],                  (* eps_c em R=rBif *)
  (* equacoes de display (TeXForm nativo) *)
  "eqAutovalor" -> ToTeX[HoldForm[\[Lambda] == -1/R]],
  "eqLimiar" -> ToTeX[HoldForm[Subscript[\[CurlyEpsilon], c] == a R^(-b)]]
|>;
ExportMacros[outPath["hw2-macros.tex"], macros];

(*==================================================================================================

  VALORES DE ACEITE -> CSV

==================================================================================================*)

ExportTable[outPath["criticos.csv"], {
  {"expoenteB", N[exponentB]},
  {"expGmax", N[expGmax]},
  {"reMaxAutovalor", N[maxReEigenvalue]},
  {"naoNormal", Boole[nonNormal]}}];

Print["[hw2] ok"];
Quit[0];
