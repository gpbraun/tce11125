(*==================================================================================================

  Shooting.wl

  Gabriel Braun, 2026

  - Metodo de tiro BVP->IVP para a equacao de Rayleigh (template de 6 passos).

==================================================================================================*)

BeginPackage["Shooting`"];

BVPToIVP::usage =
  "BVPToIVP[alpha, L] RETORNA as ICs artificiais de decaimento da eq. de Rayleigh em y = +-L " <>
  "(Passo 2): <|\"sup\" -> {v, v'} em +L, \"inf\" -> {v, v'} em -L|> (solucao ~ e^{-alpha|y|}).";

RayleighShooting::usage =
  "RayleighShooting[U, U2, {ym, yp}, {alpha, omega}, wp:20] RETORNA o residuo da dispersao " <>
  "(Wronskiano em y = 0) da eq. de Rayleigh (U - c)(v'' - a^2 v) - U'' v = 0, c = omega/alpha, " <>
  "por tiro complexo nos semidominios. Zera quando (alpha, omega) e autovalor; use com FindRoot.";

Begin["`Private`"];

(* WorkingPrecision padrao do tiro complexo; elevar a 30..50 para espectros rigidos. *)
wpShooting = 20;

(* teto de passos do NDSolve em cada semidominio (PVI rigido perto da camada critica). *)
maxShootSteps = 10^6;

(* Tiro (6 passos): ICs artificiais de decaimento (BVPToIVP); NDSolve do PVI nos dois semidominios;
   FindRoot do autovalor que zera o Wronskiano em y = 0. *)

(*
RETORNA: (Association) as ICs artificiais de decaimento (Passo 2); v ~ e^{-alpha|y|} no infinito.
- em y = +L: {1, -alpha}; em y = -L: {1, +alpha}.
*)
BVPToIVP[alpha_, lL_] := <|"sup" -> {1, -alpha}, "inf" -> {1, alpha}|>;

RayleighShooting[u_, u2_, {ym_, yp_}, {alpha_?NumericQ, omega_?NumericQ}, wp_: wpShooting] :=
  Module[{c = omega/alpha, ics, vSup, pSup, vInf, pInf, sup, inf, vv, pp, yy},
    (*
    RETORNA: (escalar complexo) o Wronskiano em y = 0 da eq. de Rayleigh por tiro (= dispersao).
    - zera quando (alpha, omega) e autovalor; usar com FindRoot.
    *)
    ics = BVPToIVP[alpha, yp];
    (* Passo 3: PVI no semidominio superior [0, yp] *)
    sup = First @ NDSolve[
      {vv'[yy] == pp[yy],
       pp'[yy] == alpha^2 vv[yy] + u2[yy] vv[yy]/(u[yy] - c),
       vv[yp] == ics["sup"][[1]], pp[yp] == ics["sup"][[2]]},
      {vv, pp}, {yy, 0, yp}, WorkingPrecision -> wp, MaxSteps -> maxShootSteps];
    {vSup, pSup} = {vv[0], pp[0]} /. sup;
    (* Passo 4: PVI no semidominio inferior [ym, 0] *)
    inf = First @ NDSolve[
      {vv'[yy] == pp[yy],
       pp'[yy] == alpha^2 vv[yy] + u2[yy] vv[yy]/(u[yy] - c),
       vv[ym] == ics["inf"][[1]], pp[ym] == ics["inf"][[2]]},
      {vv, pp}, {yy, ym, 0}, WorkingPrecision -> wp, MaxSteps -> maxShootSteps];
    {vInf, pInf} = {vv[0], pp[0]} /. inf;
    (* Passo 5: residuo = Wronskiano em y = 0 (zero quando v e v' casam) *)
    vSup pInf - pSup vInf];

End[];
EndPackage[];
