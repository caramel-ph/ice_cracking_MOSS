# Уравнения и алгоритм iceCrackingFoam

Расчёт описывает растрескивание свободного куба льда при нагреве. Поле температуры `T` определяет тепловую деформацию и удельную энергию разрушения `Gc`. Перемещения `D` и повреждение `d` уточняются поочерёдно на каждом шаге времени. Температура вычисляется один раз за шаг с постоянными теплофизическими свойствами. [Код решателя](applications/solvers/iceCrackingFoam/iceCrackingFoam.C)

## Геометрия и параметры основной конфигурации

Куб имеет сторону 10 мм. Сетка содержит $80^3 = 512\,000$ гексаэдров с ребром 0,125 мм. Грань `heated` расположена при $z=0$. Грани `heated`, `xMin`, `xMax`, `yMin` и `yMax` имеют заданную температуру 273 K. На `zMax` задан нулевой тепловой поток. Все шесть граней механически свободны. [Геометрия](system/blockMeshDict), [начальные и граничные условия T](0/T), [граничные условия D](0/D)

В начальный момент внутри куба $T_0 = T_\mathrm{ref} = 248{,}15$ K (−25 °C), $\mathbf D_0=\mathbf 0$ и $d_0=0$. При старте из каталога `0` предыдущие слои `D` инициализируются нулевым полем, что задаёт нулевую начальную скорость. Шаг времени $\Delta t=10^{-6}$ с, расчётное конечное время 0,01 с, штатный интервал записи 0,0001 с. [Свойства льда](constant/thermalProperties), [параметры времени](system/controlDict), [инициализация полей](applications/solvers/iceCrackingFoam/createFields.H#L80)

| Величина | Обозначение | Значение |
| --- | --- | --- |
| Плотность | $\rho$ | 919,289 кг/м³ |
| Удельная теплоёмкость | $C_p$ | 1964,456 Дж/(кг·K) |
| Теплопроводность | $\kappa$ | 2,3694 Вт/(м·K) |
| Коэффициент линейного расширения | $\alpha$ | $5{,}02450\times10^{-5}$ K⁻¹ |
| Модуль Юнга | $E$ | 9,332 ГПа |
| Коэффициент Пуассона | $\nu$ | 0,32521 |
| Длина регуляризации AT1 | $\ell$ | 1 мм |
| Доля остаточной жёсткости при растяжении | $k_r$ | $10^{-6}$ |

$\rho$, $C_p$, $\kappa$ и $\alpha$ заданы в `thermalProperties`. Упругие параметры, $\ell$, $k_r$ и коэффициенты закона $G_c(T)$ заданы в `mechanicalProperties`. [Теплофизические свойства](constant/thermalProperties), [механические свойства](constant/mechanicalProperties)

## Решаемые уравнения

### Теплопроводность

$$
\rho C_p \frac{\partial T}{\partial t}
= \nabla\cdot(\kappa\nabla T).
$$

На гранях с `fixedValue` выполняется $T=273$ K. На теплоизолированной грани `zeroGradient` задаёт $\partial T/\partial n=0$, где $\mathbf n$ — внешняя нормаль. При выборе `fixedGradient` для `heated` решатель задаёт $\partial T/\partial n=q_\mathrm{in}/\kappa$. Сохранённый в словаре вариант потока $q_\mathrm{in}=8000$ Вт/м² соответствует градиенту $3376{,}38$ K/м и направлен внутрь куба. Действующее условие на `heated` — `fixedValue`. [Поле T](0/T), [инициализация потока](applications/solvers/iceCrackingFoam/createFields.H#L100)

### Динамическое равновесие и термоупругость

$$
\rho\frac{\partial^2\mathbf D}{\partial t^2}
= \nabla\cdot\boldsymbol{\sigma},
\qquad
\boldsymbol{\sigma}\mathbf n=\mathbf 0
\quad\text{на внешних гранях}.
$$

Тензор упругих деформаций учитывает изотропное тепловое расширение. Используется приближение малых деформаций.

$$
\boldsymbol{\varepsilon}_e
= \operatorname{sym}(\nabla\mathbf D)
-\alpha(T-T_\mathrm{ref})\mathbf I,
\qquad
\mu=\frac{E}{2(1+\nu)},
\qquad
\lambda=\frac{E\nu}{(1+\nu)(1-2\nu)}.
$$

Пусть $\varepsilon_a$ и $\mathbf v_a$ — главные деформации и их направления, а $\langle x\rangle_+=\max(x,0)$. Из положительных главных деформаций строятся растягивающая часть тензора, плотность упругой энергии растяжения $\psi^+$ и соответствующая часть напряжений $\boldsymbol{\sigma}_+$.

$$
(\boldsymbol{\varepsilon}_e)_+
=\sum_{a=1}^{3}\langle\varepsilon_a\rangle_+
\mathbf v_a\otimes\mathbf v_a,
\qquad
\psi^+
=\frac{\lambda}{2}
\langle\operatorname{tr}\boldsymbol{\varepsilon}_e\rangle_+^2
+\mu\sum_{a=1}^{3}\langle\varepsilon_a\rangle_+^2.
$$

$$
\begin{aligned}
\boldsymbol{\sigma}_+
&=\lambda\langle\operatorname{tr}\boldsymbol{\varepsilon}_e\rangle_+\mathbf I
+2\mu(\boldsymbol{\varepsilon}_e)_+,\\
g(d)&=k_r+(1-k_r)(1-d)^2,\\
\boldsymbol{\sigma}
&=\lambda\operatorname{tr}(\boldsymbol{\varepsilon}_e)\mathbf I
+2\mu\boldsymbol{\varepsilon}_e+(g(d)-1)\boldsymbol{\sigma}_+ .
\end{aligned}
$$

При росте $d$ от 0 до 1 множитель $g(d)$ снижает вклад растягивающих напряжений от полной до остаточной жёсткости. `psiPlus` передаёт растягивающую энергию в уравнение AT1. [Реализация деформаций и напряжений](applications/solvers/iceCrackingFoam/iceCrackingFoam.C#L30)

### Фазовое поле трещины AT1

$G_c$ имеет единицы Дж/м² и вычисляется по температуре в кельвинах. $T_m=273{,}15$ K — температура плавления в законе $G_c(T)$.

$$
G_c(T)=1{,}008\times10^{-4}
\left[87{,}7+36{,}2\ln\!\left(
\frac{|T-T_m|}{1\,\mathrm K}\right)\right]^2
\quad [\mathrm{J/m^2}].
$$

При фиксированных $T$ и $\mathbf D$ подзадача AT1 минимизирует зависящую от $d$ часть энергии под ограничением необратимости. $d^n$ — принятое значение на предыдущем временном шаге. На границе поток фазового поля равен нулю.

$$
\mathcal E_d(d)=\int_\Omega
\left[g(d)\psi^++\frac{3G_c(T)}8
\left(\frac{d}{\ell}+\ell|\nabla d|^2\right)\right]\mathrm dV,
\qquad d^n\le d^{n+1}\le 1,
\qquad
\mathbf n\cdot\left(\frac{3G_c\ell}{4}\nabla d\right)=0.
$$

Введём $\eta=2(1-k_r)\psi^+$, $a=3G_c\ell/4$ и $b_0=3G_c/(8\ell)$. В ячейках, где границы допустимого интервала не активны, уравнение имеет вид

$$
\eta d-\nabla\cdot(a\nabla d)=\eta-b_0.
$$

Для $\mathcal R(d)=\eta d-\nabla\cdot(a\nabla d)-\eta+b_0$ условия оптимальности при $d^n<1$ имеют вид $\mathcal R\ge 0$ на нижней границе, $\mathcal R=0$ внутри интервала и $\mathcal R\le 0$ на верхней границе. При $d^n=1$ поле остаётся равным 1. Переменный $G_c(T)$ входит в градиентный поток через $a$ внутри дивергенции. Эволюция повреждения складывается из последовательности таких ограниченных задач. [Сборка уравнения AT1](applications/solvers/iceCrackingFoam/iceCrackingFoam.C#L297), [границы d](0/d), [вариационная постановка градиентного повреждения](https://doi.org/10.1177/1056789510386852)

## Дискретизация и линейные решатели

Уравнения дискретизируются методом конечных объёмов. Для градиентов и дивергенции задана схема `Gauss linear`, для лапласиана — `Gauss linear uncorrected`. Для `ddt(T)` используется неявный `Euler` первого порядка. Для `d2dt2(D)` выбран отдельный `Euler`. При постоянном шаге он использует три временных слоя. [Схемы проекта](system/fvSchemes), [Euler для первой производной](https://doc.openfoam.com/2306/tools/processing/numerics/schemes/time/rtm/Euler/), [Euler для второй производной](https://api.openfoam.com/2506/classFoam_1_1fv_1_1EulerD2dt2Scheme.html)

$$
\left.\partial_t T\right|_{t^{n+1}}\approx\frac{T^{n+1}-T^n}{\Delta t},
\qquad
\left.\partial_{tt}\mathbf D\right|_{t^{n+1}}
\approx\frac{\mathbf D^{n+1}-2\mathbf D^n+\mathbf D^{n-1}}{\Delta t^2}.
$$

В уравнении перемещений инерция и вспомогательный лапласиан с коэффициентом $K_\mathrm{aux}=\lambda+2\mu$ входят в матрицу. Силу на общей грани соседних ячеек $\mathbf F_f^{[k]}=\boldsymbol{\sigma}_f^{[k]}\mathbf S_f$ и нормальную производную для явной поправки вычисляют из текущего приближения $[k]$. $\operatorname{div}_h$ суммирует потоки через грани и делит их на объём ячейки. $\mathbf S_f$ — вектор площади грани.

$$
\rho(\partial_{tt,h}\mathbf D)^{[k+1]}
=\nabla_h\cdot(K_\mathrm{aux}\nabla_h\mathbf D^{[k+1]})
+\operatorname{div}_h
\left(\mathbf F_f^{[k]}-K_\mathrm{aux}|\mathbf S_f|
(\partial_n\mathbf D^{[k]})_f\right).
$$

На внешних гранях $\mathbf F_f^{[k]}=\mathbf 0$. Поправка компенсирует поток вспомогательного лапласиана и задаёт нулевую внешнюю силу в дискретном балансе. Градиент `fixedGradient` для `D` уточняется по вычисленным поверхностным напряжениям перед каждой сборкой. [Дискретное уравнение D](applications/solvers/iceCrackingFoam/iceCrackingFoam.C#L120)

| Поле | Линейный решатель | Предобусловливатель или сглаживатель | `tolerance` | `relTol` | Дополнительные настройки |
| --- | --- | --- | --- | --- | --- |
| `T` | `PCG` | `DIC` | $10^{-11}$ | 0 | |
| `D` | `GAMG` | `DICGaussSeidel`, сглаживатель | $10^{-8}$ | 0,03 | `maxIter 35`, `nCellsInCoarsestLevel 20`, `cacheAgglomeration true`, `log 0` |
| `d` | `PCG` | `FDIC` | $10^{-5}$ | 0 | `minIter 5` |

`PCG` — метод предобусловленных сопряжённых градиентов для симметричных положительно определённых систем. `DIC` использует неполную факторизацию Холецкого. `FDIC` применяет тот же принцип и заранее вычисляет часть коэффициентов для повторного использования внутри одного линейного решения. Для `d` диффузионный член симметричен, $\eta$ добавляет неотрицательную диагональ, а активные ограничения учитываются исключением зафиксированных значений из соседних строк. [Настройки fvSolution](system/fvSolution#L18), [PCG](https://doc.openfoam.com/2306/tools/processing/numerics/solvers/cg/rtm/PCG/), [DIC](https://doc.openfoam.com/2606/tools/processing/numerics/solvers/cg/rtm/preconditioner-DIC/), [FDIC](https://doc.openfoam.com/2212/tools/processing/numerics/solvers/cg/rtm/preconditioner-FDIC/)

`GAMG` решает систему перемещений многосеточными V-циклами. Остаток переносится на укрупнённые уровни, а поправка — обратно на мелкие. Сглаживатель `DICGaussSeidel` последовательно применяет проходы DIC и Гаусса — Зейделя. Для симметричной системы на самом грубом уровне стандартный `GAMG` использует `PCG` с `DIC`. `maxIter` ограничивает число V-циклов за вызов, `nCellsInCoarsestLevel` задаёт ориентир при укрупнении, `cacheAgglomeration` сохраняет иерархию между вызовами. `log 0` подавляет вывод обычного отчёта `GAMG` в журнал. [GAMG](https://doc.openfoam.com/2212/tools/processing/numerics/solvers/multigrid/rtm/GAMG/), [DICGaussSeidel](https://doc.openfoam.com/2306/tools/processing/numerics/solvers/smooth/rtm/DICGaussSeidel/)

`tolerance` задаёт абсолютный порог нормированной линейной невязки. Положительный `relTol` также разрешает завершить решение при соответствующем уменьшении невязки относительно начальной. `relTol 0` отключает относительный критерий. `minIter 5` для `d` задаёт минимум итераций PCG при вызове линейного решателя. [Управление невязками OpenFOAM](https://doc.openfoam.com/2212/tools/processing/numerics/solvers/residuals/)

## Алгоритм одного временного шага

1. Обновить граничные значения и решить уравнение `T` на новом временном слое. Вычислить $\alpha(T-T_\mathrm{ref})$ и $G_c(T)$. Зафиксировать принятое поле $d^n$ как нижнюю границу повреждения на весь шаг.
2. При текущем `d` обновить граничные градиенты `D`, собрать уравнение движения и вызвать `GAMG`. Измерить максимальную по ячейкам норму поправки $\Delta\mathbf D$. Если она выше `displacementTolerance`, применить ускорение Эйткена к `D` и повторить корректор перемещений.
3. При выполненном допуске по `D` вычислить $\psi^+$ и решить AT1 методом активного набора. Измерить максимальную по ячейкам величину $\Delta d$ относительно значения на входе в подзадачу AT1. Если поправка выше `damageTolerance`, применить ускорение Эйткена к `d`, спроецировать её результат в $[d^n,1]$ и вернуться к перемещениям. При этом история ускорения `D` сбрасывается.
4. При выполненных допусках вычислить `sigma` и `sigma1`. Записать поля в предусмотренный момент и перейти к следующему шагу. [Временной цикл](applications/solvers/iceCrackingFoam/iceCrackingFoam.C#L395)

### Внутренние итерации активного набора

Для текущих `T` и $\psi^+$ решатель собирает систему $A d=\mathbf b$. По диагонали $A_{ii}$ и остатку $r_i=(\mathbf b-Ad)_i$ вычисляется пробное значение и его проекция на допустимый интервал.

$$
d_i^\mathrm{trial}=d_i+\frac{r_i}{A_{ii}},
\qquad
d_i^\mathrm{proj}=\min\!\left(1,\max(d_i^n,d_i^\mathrm{trial})\right),
\qquad
e_\mathrm{proj}=\max_i|d_i^\mathrm{proj}-d_i|.
$$

Когда $e_\mathrm{proj}\le10^{-7}$, подзадача AT1 завершена. В противном случае на достигнутых границах фиксируются значения $d_i^n$ или 1. Вклады зафиксированных соседей переносятся в правую часть, в том числе через границы MPI-поддоменов. `PCG + FDIC` вызывается, если приведённая к исходной диагонали невязка системы с ограничениями превышает `damageTolerance`. После решения значения снова ограничиваются интервалом $[d^n,1]$, затем активный набор пересчитывается. Код допускает до 100 обновлений активного набора за вызов. [Активные ограничения и расчёт невязки](applications/solvers/iceCrackingFoam/iceCrackingFoam.C#L231)

### Ускорение Эйткена

Для `D` и `d` хранятся собственные истории поправок. Если $\mathbf r_k$ — очередная поправка до релаксации, $\Delta\mathbf r_k=\mathbf r_k-\mathbf r_{k-1}$, то множитель обновляется по формуле

$$
\omega_k=\operatorname{clip}_{[\omega_\mathrm{min},\omega_\mathrm{max}]}
\left(-\omega_{k-1}
\frac{\langle \mathbf r_{k-1},\Delta\mathbf r_k\rangle}
{\langle\Delta\mathbf r_k,\Delta\mathbf r_k\rangle}\right).
$$

Скалярные произведения суммируются по ячейкам всех MPI-процессов. Начальное значение $\omega$ равно 1. Для `D` диапазон составляет $[0{,}5,3]$, для `d` — $[0{,}5,8]$ при `damageRelaxationMax 8`. Ускорение меняет следующую итерацию. Допуски проверяются по поправкам до ускорения. [Обновления D и d](applications/solvers/iceCrackingFoam/iceCrackingFoam.C#L434), [внешние настройки](system/fvSolution#L48)

### Приём шага и критерии остановки

| Критерий | Значение в основной конфигурации |
| --- | --- |
| Максимальная норма поправки перемещений перед вычислением $\psi^+$ | `displacementTolerance` = $10^{-9}$ м |
| Максимальная проецированная невязка активного набора | `damageTolerance` = $10^{-7}$ |
| Максимальное изменение $d$ за вызов AT1 для приёма шага | `damageTolerance` = $10^{-7}$ |
| Общий предел внешних корректоров на шаг | `nCorrectors` = 5000 |

Два применения `damageTolerance` проверяют разные величины. Проецированная невязка показывает, насколько текущий `d` удовлетворяет ограниченной подзадаче AT1. Изменение `d` между входом и выходом из AT1 показывает, требуется ли снова обновлять `D`. В журнале `Correctors` считает проходы внешнего цикла, включая проходы с одним решением `D`. Сообщение `Staggered iterations did not converge` означает исчерпание общего лимита. Сообщение `The AT1 active set did not converge` означает исчерпание внутреннего лимита активного набора. [Критерии в коде](applications/solvers/iceCrackingFoam/iceCrackingFoam.C#L342), [проверка внешнего лимита](applications/solvers/iceCrackingFoam/iceCrackingFoam.C#L537)

Температурная проверка учитывает ячейки и граничные значения. При $T_\mathrm{max}\ge273{,}05$ K решатель сохраняет вычисленный шаг и завершает расчёт. Если уже после решения теплопроводности $T_\mathrm{max}$ достигает первого нуля $G_c$ при нагреве, около 273,06131 K, срабатывает аварийная остановка до решения механики. [Температурный порог](constant/thermalProperties), [проверка закона Gc](applications/solvers/iceCrackingFoam/createFields.H#L70), [проверки шага](applications/solvers/iceCrackingFoam/iceCrackingFoam.C#L399)

В результатах сохраняются `T`, `D`, `d` и вычисленные поля `Gc`, `psiPlus`, `sigma` и `sigma1`. `sigma1` — наибольшее главное напряжение. В журнал выводятся число корректоров, температура грани `heated`, средняя по объёму и максимальная температуры, минимальное `Gc`, максимальные `sigma1` и `d`. [Запись и диагностика](applications/solvers/iceCrackingFoam/iceCrackingFoam.C#L550)
