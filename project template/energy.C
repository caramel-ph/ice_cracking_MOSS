volScalarField& he = thermo_.he();

fvScalarMatrix EEqn
(
    fvm::ddt(rho, he) + mvConvection->fvmDiv(phi, he)
  + fvc::ddt(rho, K) + fvc::div(phi, K)
  + pressureWork
    (
        he.name() == "e"
      ? mvConvection->fvcDiv(phi, p/rho)()
      : -dpdt
    )
  + thermophysicalTransport->divq(he)
 ==
    reaction->Qdot()
  + (
        buoyancy.valid()
      ? fvModels().source(rho, he) + rho*(U & buoyancy->g)
      : fvModels().source(rho, he)
    )
);
...
EEqn.solve();
...