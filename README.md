# Thermal Cracking of an Ice Cube

OpenFOAM v2606 simulation case. The cube measures 10 × 10 × 10 mm, with an initial
temperature of −18 °C. Through the face `heated` (`z = 0`) The cube receives
8,000 W/m², or 0.8 W. The remaining five faces are thermally insulated.
The surface forces on all six faces are zero. The initial cube is homogeneous,
isotropic, and free of initial cracks.

## Launch and Fields

```bash
./Allrun
```

`Allrun` loads the `wmake` solver, builds the `blockMesh` grid, and runs
the simulation. In this environment, the script activates OpenFOAM v2606 as needed.
On another machine, load the environment for this version of OpenFOAM before running the script.

ДTo run in parallel, use `bash Allrun-parallel`. By default, it runs maximum MPI processes. You can specify the number explicitly,
for example, `bash Allrun-parallel 8`. The script partitions the grid using the Scotch method,
runs the solver via MPI, and collects the recorded fields into standard
time directories. The parallel run log is written to
`log.iceCrackingFoam.parallel`. The number of processes is written to
`system/decomposeParDict`.

The `./Allreconstruct` command collects the frames saved during
the parallel calculation or after it has stopped. The script checks the fields
in all `processorN` directories, adds new complete frames,
and creates `ice_cracking.foam` for ParaView. The reconstruction log is written
to `log.reconstructPar.partial`.

Before a new run, the `./Allclean` command deletes the computed fields,
the generated mesh, the subdomain directories, the post-processing files, and the
computation logs.

| File or directory | Contents |
| --- | --- |
| `0/` | Initial and boundary conditions for `T`, `D`, and `d` |
| `constant/thermalProperties` | Thermophysical constants, heat flux, and stop temperature |
| `constant/mechanicalProperties` | Elastic constants, Gc law, and AT1 parameters |
| `system/` | Mesh, time step, schemes, and solution parameters |
| `applications/solvers/iceCrackingFoam/` | Source C++ code for the solver |
| `log.iceCrackingFoam` | Temperatures, maximum tensile stress, and maximum damage by time step |

To view the file, open `ice_cracking.foam` in ParaView. The fields `T` and `D`
are in kelvins and meters. `sigma` is the stress tensor in Pa, `sigma1` is
its maximum principal stress, and `Gc` is the specific fracture energy in
J/m², and `psiPlus` is the elastic tensile energy density in J/m³.
The dimensionless field `d` ranges from 0 (intact ice) to 1 (completely fractured
material).

## Geometry and Faces of a Cube

`system/blockMeshDict` specifies eight vertices with coordinates ranging from 0 to 1.
`scale 0.01;` converts them to a range from 0 to 0.01 m along each axis.
In the `blocks` section, the entry `(36 36 36)` specifies the number of cells along the three axes.
`blockMesh` writes a list of patches to `constant/polyMesh/boundary`,
including the number of faces `nFaces` and the index of the first face `startFace`.

| Patch | Plane |
| --- | --- |
| `heated` | z = 0 |
| `zMax` | z = 0.01 m |
| `xMin` | x = 0 |
| `xMax` | x = 0.01 m |
| `yMin` | y = 0 |
| `yMax` | y = 0.01 m |

The remaining five patches belong to the `insulated` group, which sets
`zeroGradient` by default. For a specific condition, add
the name of the desired patch to the `boundaryField` in the `0/T` file. A named block
takes precedence over the group. For example, for the `xMax` wall at −10 °C:

```foam
xMax
{
    type    fixedValue;
    value   uniform 263.15;
}
```

After modifying the patch list, run `./Allrun` to build a new
mesh. To preserve the previous calculation, save its mesh and fields
together in a separate copy of the case.

## Heating Conditions

In constant heat flux mode, change `heatFluxValue` in
`constant/thermalProperties`. The value is specified in W/m²; a positive
flux is directed toward the interior of the cube.

For a constant temperature, replace the `heated` block inside
`boundaryField` in `0/T` with the following block. In the example, the face is maintained
at −10 °C.

```foam
heated
{
    type    fixedValue;
    value   uniform 263.15;
}
```

The `T` field is specified in kelvins. The initial temperature inside the cube is set by
`internalField`, which defaults to 255.15 K from `initialTValue`.
As long as the maximum temperature inside the cube and at its boundaries remains below
`stopTemperature` (by default, −0.5 °C), the simulation continues until `endTime`
in `system/controlDict`.
When switching simulation modes, use a separate copy of the case to preserve
the fields and log of the original run.

## Properties of Ice Ih

| Constant | Value | Source |
| --- | --- | --- |
| Density ρ | 919.289 kg/m³ | [IAPWS R10-06](https://iapws.org/technical-guidance/release/Ice-2009), −18 °C and 101,325 Pa
| Specific heat capacity Cₚ | 1964.456 J/(kg·K) | [IAPWS R10-06](https://iapws.org/technical-guidance/release/Ice-2009), 
| Linear thermal expansion α | 5.02450 × 10⁻⁵ К⁻¹ | [IAPWS R10-06](https://iapws.org/technical-guidance/release/Ice-2009), one-third of the volume coefficient at −18 °C |
| Thermal conductivity κ | 2.3694 W/(m·K) | [Bonales и др.](https://doi.org/10.1080/10942912.2017.1306551), [amendment to the formula](https://doi.org/10.1080/10942912.2018.1482123), slow-frozen ice at −18 °C |
| Young's modulus E | 9.332 GPa | [Gammon и др.](https://doi.org/10.3189/S0022143000030355), Table VIII, isotropic average at −16 °C |
| Poisson's ratio ν | 0.32521 | [Gammon и др.](https://doi.org/10.3189/S0022143000030355), tab. VIII |

## Model

Initially, the heat conduction equation is solved at each step. The temperature
determines the thermal strain `alpha*(T - TRef)*I` and the specific
failure energy. The solver then iteratively refines the small displacements and
damage. In the momentum equation, inertia is conserved, so all faces can
remain free. Damage reduces only the tensile component of
the elastic stresses. Conductivity is constant in this formulation. [Ruan и др.](https://arxiv.org/html/2208.02336), [Miehe и др.](https://doi.org/10.1016/j.cma.2010.04.011)

The AT1 functional contains the term `(3/8)*Gc*(d/ell + ell*|grad(d)|²)`. When
`Gc` is variable, the gradient flux takes the form `(3/4)*Gc*ell*grad(d)`.
At the boundary, the normal component of this flux is zero. The projected active
set imposes the constraints `d_previous ≤ d ≤ 1`. The regularization scale
`ell = 1 mm` is chosen for the 36³ grid and, together with `Gc`, determines the threshold
for damage initiation. The residual stiffness is equal to 10⁻⁶. [Pham и др.](https://doi.org/10.1177/1056789510386852)

The specified law is used with `T` in kelvins and the logarithmic argument
`|T − 273.15 K| / (1 K)`. At −18 °C, it yields `Gc = 3.72873 J/m²`.
The associated experimental law for the shear viscosity of granular
snow ice has been verified at temperatures ranging from −15 to −6 °C. Beyond this range,
the formula is extrapolated. The basic calculation ends at the first step,
where the temperature reaches −0.5 °C. This limit is chosen so that `Gc` becomes zero at
−0.08869 °C. The scope of the problem is limited to solid ice.
[Han и др., fig. 12](https://www.mdpi.com/2073-4441/16/23/3358)
