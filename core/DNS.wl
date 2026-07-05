(*==================================================================================================

  DNS.wl

  Gabriel Braun, 2026

  - Integracao temporal 1D da equacao de Burgers modificada por metodo das linhas.

==================================================================================================*)

BeginPackage["DNS`"];

SimulateBurgers::usage =
  "SimulateBurgers[{Re, R, A}, {L, n}, {u0, T}] RETORNA a InterpolatingFunction u(x,t) de " <>
  "d_t u = (1/Re) d_xx u - u d_x u + R(u - f) + A f em [0,L]x[0,T] (f = 1 + A x; BCs " <>
  "u(0,t) = 1, d_x u(L,t) = A) por NDSolve (metodo das linhas, ~n pontos); u0 = c.i.";

EnergyNorm::usage =
  "EnergyNorm[sol, {A, L}, t] RETORNA a energia da perturbacao " <>
  "E(t) = NIntegrate[(u(x,t) - f(x))^2, {x, 0, L}], f = 1 + A x.";

Begin["`Private`"];

SimulateBurgers[{re_, r_, a_}, {l_, n_}, {u0_, t_}] := Module[{u, x, tt, f},
  (*
  SIMULA: (InterpolatingFunction) d_t u = (1/Re) d_xx u - u d_x u + R(u-f) + A f, x in [0,L].
  - f = 1 + A x; BCs u(0,t) = 1, d_x u(L,t) = A; u0 = c.i.; metodo das linhas, ~n pontos.
  *)
  f[xx_] := 1 + a xx;
  NDSolveValue[{
      D[u[x, tt], tt] + u[x, tt] D[u[x, tt], x] ==
        (1/re) D[u[x, tt], {x, 2}] + r (u[x, tt] - f[x]) + a f[x],
      u[0, tt] == 1, Derivative[1, 0][u][l, tt] == a,
      u[x, 0] == u0[x]},
    u, {x, 0, l}, {tt, 0, t},
    Method -> {"MethodOfLines",
      "SpatialDiscretization" -> {"TensorProductGrid", "MinPoints" -> n, "MaxPoints" -> n}}]];

(*
RETORNA: (escalar) a energia da perturbacao u' = u - f no instante t (f = 1 + A x).
- E(t) = NIntegrate[(u(x,t) - f(x))^2, {x, 0, L}].
*)
EnergyNorm[sol_, {a_, l_}, t_] := NIntegrate[(sol[x, t] - (1 + a x))^2, {x, 0, l}];

End[];
EndPackage[];
