#!/usr/bin/env wolframscript
(*==================================================================================================

  hw1-bifurcacao-subcritica.wls

  Gabriel Braun, 2026

  - Bifurcacao subcritica do quintico x' = a x + 2 x^3 - x^5: pontos fixos, dispersao, edge state.

==================================================================================================*)

(*==================================================================================================

  PRELIMINARES

==================================================================================================*)

$RepoRoot = NestWhile[DirectoryName, $InputFileName,
  ! FileExistsQ[FileNameJoin[{#, "Makefile"}]] &, 1, 20];
Get[FileNameJoin[{$RepoRoot, "core", "Stability.wl"}]];

$Out = FileNameJoin[{$RepoRoot, "hw1-bifurcacao-subcritica", "results"}];
If[! DirectoryQ[$Out], CreateDirectory[$Out]];

(*
RETORNA: (caminho) o caminho de 'name' dentro de results/ do HW.
*)
outPath[name_] := FileNameJoin[{$Out, name}];

assumptions = Join[BaseAssumptions, {a \[Element] Reals, eps > 0, xn != 0}];

(*==================================================================================================

  EQUACAO DE GOVERNO

==================================================================================================*)

(*
RETORNA: (expressao) o lado direito simbolico da EDO, a x + 2 x^3 - x^5 (parametro global a).
*)
f[xx_] := a xx + 2 xx^3 - xx^5;
govEq = {f[x[t]] - x'[t]};

(*==================================================================================================

  ESTADO-BASE (PONTOS FIXOS): ORDEM EPS^0

==================================================================================================*)

perturbationRule = {x -> Function[tt, xs + eps xd[tt]]};
govEqPerturbed = govEq /. perturbationRule;

baseEq = BaseOrder[govEqPerturbed, eps];
fixedPoints = xs /. Solve[First[baseEq] == 0, xs];
Print["[hw1] pontos fixos: ", fixedPoints];

(*==================================================================================================

  PERTURBACAO LINEAR + MODO NORMAL -> RELACAO DE DISPERSAO

==================================================================================================*)

linearEq = LinearOrder[govEqPerturbed, eps, xd[t]];
normalModeRule = {xd -> Function[tt, xn Exp[-I w tt]]};
modalEq = Simplify[(linearEq /. normalModeRule)/(xn Exp[-I w t]), Assumptions -> assumptions];
dispersion = First[Solve[modalEq[[1]] == 0, w]];
Print["[hw1] relacao de dispersao: ", dispersion];

(*==================================================================================================

  FUNCOES AUXILIARES (RAMOS, TAXA, TRAJETORIAS)

==================================================================================================*)

(*
RETORNA: (ponto fixo) o ramo externo estavel, x_s = Sqrt[1 + Sqrt[1 + a]].
*)
outerBranch[av_] := Sqrt[1 + Sqrt[1 + av]];

(*
RETORNA: (ponto fixo) o ramo interno = edge state instavel, x_s = Sqrt[1 - Sqrt[1 + a]].
*)
innerBranch[av_] := Sqrt[1 - Sqrt[1 + av]];

(*
RETORNA: (sigma) a taxa de crescimento sigma = f'(xs) = a + 6 xs^2 - 5 xs^4.
*)
growthRate[xsv_, av_] := av + 6 xsv^2 - 5 xsv^4;

(*
RETORNA: (escalar) o lado direito numerico da EDO, a x + 2 x^3 - x^5.
*)
quinticRHS[xx_, av_] := av xx + 2 xx^3 - xx^5;

(*
RETORNA: (escalar) o potencial V(x) = -(a x^2/2 + x^4/2 - x^6/6) do gradiente x' = -V'(x).
- minimos de V = ramos estaveis; maximos = estados de borda.
*)
potential[xx_, av_] := -(av xx^2/2 + xx^4/2 - xx^6/6);

(*
RESOLVE: (InterpolatingFunction x(t)) a trajetoria por NDSolveValue, com x(0) = xs + eps.
*)
trajectory[av_, xsv_, e_, tf_] :=
  NDSolveValue[{x'[t] == quinticRHS[x[t], av], x[0] == xsv + e}, x, {t, 0, tf}];

(*==================================================================================================

  BIFURCACOES -> CSV (CRITERIOS DE ACEITE)

==================================================================================================*)

bifurcations = StationaryBifurcations[f[x], {x, a}];
Print["[hw1] bifurcacoes: ", bifurcations];

ExportTable[outPath["bifurcacoes.csv"],
  Prepend[{#["tipo"], N[#["p"]], N[#["x"]]} & /@ bifurcations, {"tipo", "alpha", "x"}]];

alphaSaddleNode = Min[Cases[bifurcations, b_ /; b["tipo"] == "sela-no"   :> b["p"]]];
alphaPitchfork = First[Cases[bifurcations, b_ /; b["tipo"] == "forquilha" :> b["p"]]];

ExportTable[outPath["criticos.csv"],
  {{"selaNoAlpha", N[alphaSaddleNode]}, {"forquilhaAlpha", N[alphaPitchfork]}}];
ExportTable[outPath["pontos_fixos.csv"],
  Prepend[{ToString[InputForm[#]]} & /@ fixedPoints, {"x*(alpha)"}]];

(*==================================================================================================

  MACROS DE CURVAS ANALITICAS + ESCALARES (PGFPLOTS)

==================================================================================================*)

(* xz = variavel espacial; tz = variavel temporal (dummies de ToPgfplots; viram 'x' no pgfplots). *)
xEdge = innerBranch[-0.25];   (* limiar do edge state em alpha = -0.25 *)
xOuterVal = outerBranch[-0.25];   (* ramo externo estavel em alpha = -0.25 *)

macros = <|
  "bifExterno" -> ToPgfplots[outerBranch[a], a],
  "bifInterno" -> ToPgfplots[innerBranch[a], a],
  "sigTrivial" -> ToPgfplots[a, a],
  "sigExterno" -> ToPgfplots[growthRate[outerBranch[a], a], a],
  "sigInterno" -> ToPgfplots[growthRate[innerBranch[a], a], a],
  (* potencial V(x) = -int f dx (paisagem de energia): bistabilidade e barreira do edge state *)
  "potUm" -> ToPgfplots[potential[xz, -13/10], xz],
  "potDois" -> ToPgfplots[potential[xz, -1/2], xz],
  "potTres" -> ToPgfplots[potential[xz, 0], xz],
  "potQuatro" -> ToPgfplots[potential[xz, 3/10], xz],
  "xEdge" -> xEdge,
  "xExternoVal" -> xOuterVal,
  "bifSelaAlpha" -> alphaSaddleNode,
  "bifForqAlpha" -> alphaPitchfork,
  (* equacoes de display (TeXForm nativo), auto-geradas da derivacao *)
  "eqFRHS" -> ToTeX[HoldForm[\[Alpha] x + 2 x^3 - x^5]],
  "eqFixos" -> ToTeX[HoldForm[Subscript[x, s]^2 == 1 \[PlusMinus] Sqrt[1 + \[Alpha]]]],
  "bifInternoTeX" -> ToTeX[innerBranch[\[Alpha]]],
  "eqSigmaRHS" -> ToTeX[HoldForm[\[Alpha] + 6 Subscript[x, s]^2 - 5 Subscript[x, s]^4]]
|>;

(*==================================================================================================

  SIMULACOES: APROX. LINEARES (MACROS) + TRAJETORIAS NDSOLVE (.DAT)

==================================================================================================*)

letters = {"A", "B", "C", "D"};
cases = {
  <|"id" -> "Um", "av" -> -3/2, "xs" -> 0, "tf" -> 4,
    "eps" -> {-8/10, -3/10, 3/10, 8/10}|>,
  <|"id" -> "Dois", "av" -> -1/4, "xs" -> 0, "tf" -> 15,
    "eps" -> {-105/100 xEdge, -95/100 xEdge, 95/100 xEdge, 105/100 xEdge}|>,
  <|"id" -> "Tres", "av" -> -1/4, "xs" -> xOuterVal, "tf" -> 3,
    "eps" -> {-3/10, -15/100, 15/100, 3/10}|>,
  <|"id" -> "Quatro", "av" -> 1/4, "xs" -> 0, "tf" -> 18,
    "eps" -> {-8/100, -3/100, 3/100, 8/100}|>};

(* Do por caso: cada iteracao escreve um .dat e acumula macros \lin<id><letra> (colateral). *)
Do[
  Module[{id, av, xsv, epsL, tf, sig, solutions, npts, table},
    id = cases[[k]]["id"];
    av = cases[[k]]["av"];
    xsv = cases[[k]]["xs"];
    epsL = cases[[k]]["eps"];
    tf = cases[[k]]["tf"];
    sig = growthRate[xsv, av];
    (* aprox. linear xs + eps e^{sigma t} por epsilon -> macro \lin<id><letra> *)
    Do[AssociateTo[macros,
        ("lin" <> id <> letters[[j]]) -> ToPgfplots[xsv + epsL[[j]] Exp[sig tz], tz]],
      {j, Length[letters]}];
    AssociateTo[macros, "tf" <> id -> tf];
    (* trajetorias nao-lineares (NDSolve) -> tabela t nl1..nl4 *)
    solutions = trajectory[av, xsv, #, tf] & /@ epsL;
    npts = 200;
    table = Table[Prepend[(#[t] & /@ solutions), N[t]], {t, 0, tf, tf/npts}];
    ExportData[outPath["sim-" <> id <> ".dat"], table, {"t", "nl1", "nl2", "nl3", "nl4"}];
  ],
  {k, Length[cases]}];

(*==================================================================================================

  ESCREVE O ARQUIVO DE MACROS

==================================================================================================*)

ExportMacros[outPath["hw1-macros.tex"], macros];

Print["[hw1] sela-no em alpha = ", alphaSaddleNode, " ; forquilha em alpha = ", alphaPitchfork];
Print["[hw1] ok"];
Quit[0];
