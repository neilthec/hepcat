(* Run from the checkout root after the C++ generator, with
   HEPCAT_LOOP_FORMULA pointing to its vertex.wl file. *)
Get[FileNameJoin[{"source", "HEPCAT.wl"}]];
path = Environment["HEPCAT_LOOP_FORMULA"];
If[!StringQ[path] || !FileExistsQ[path], Print["Missing exported vertex"]; Exit[1]];
{exportedMassRules, exportedElectronVertex} = Get[path];
If[Length[exportedMassRules] != 3, Exit[2]];
Begin["HEPCATNative`Symbols`"];
(* Positive photon mass, mu=m and the residue subtraction from the
   derivative of the electron two-point function. The test has m=1. *)
residue = NIntegrate[
    2 (1-t) Log[t^2+(1-t)/4]+4 t (1-t) (1+t)/(t^2+(1-t)/4),
    {t,0,1}, WorkingPrecision -> 35, PrecisionGoal -> 20];
vertexValue = Global`exportedElectronVertex /. {
    EE -> 3/5, Me -> 1, LoopLambda -> 1/2,
    LoopField[_,_] :> residue,
    LoopWave[_,i_,j_] :> If[j==1,If[i==1,3,3/2]/Sqrt[9/2],0],
    LoopPolarization[3,i_,j_] :> KroneckerDelta[i,j],
    LoopP[k_,i_,j_] :> If[i==j,{{2,1/2},{-1/2,-2},{-3/2,3/2}}[[k,i]],0]};
(* x1=u, x2=(1-u)v. The square-to-triangle Jacobian is 1-u. *)
integrateVertex[n_] := Module[{nodes, weights, z, f},
    nodes = z /. NSolve[LegendreP[n, 2 z - 1]==0,z,Reals,WorkingPrecision->35];
    weights = (1/((1-#^2) (n LegendreP[n-1,#]/(1-#^2))^2)& /@ (2 nodes-1));
    vertexValue /. LoopSimplex[3,expr_] :> (
        f = Function[{u,v},Evaluate[(1-u) (expr /. {
            LoopX[1]->u,LoopX[2]->(1-u)v,LoopX[3]->(1-u)(1-v)})]];
        weights . Outer[f,nodes,nodes] . weights)
];
value = integrateVertex[24];
If[!TrueQ[Abs[value-integrateVertex[20]]<10^-12],Exit[4]];
expected = -(3/5)^3/(16 Pi^2) (2 (-2.115430593663622) - 9/8 (0.626533712583389));
Print["Integrated symbolic vertex = ",N[value,15],", reference = ",expected];
If[!TrueQ[Abs[value-expected]<10^-12],Exit[3]];
End[];
Exit[0];
