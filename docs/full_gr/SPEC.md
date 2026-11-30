# NS_Cowling Full-GR General-Mode Solver — 설계 명세

작성일: 2026-12-01 (Asia/Seoul). 상태: **PROPOSED / 과학 구현 NOT_RUN**.

## 1. 목표와 기준점

기존의 source-locked Cowling 연구 solver를, 지정한 별의 평형과 물질 모형에 대해 선형 Einstein–matter 섭동을 풀고 일반적인 모드 계열·복소 고유주파수·불안정/중성 부문·연속 스펙트럼 응답을 제공하는 연구용 플랫폼으로 확장한다. 연구자가 결과를 논문·비교계산에 사용할 수 있도록 모형, 근, 모드 식별, 오차, 탐색 범위의 근거를 각각 보존한다.

현재 원격과 사용자 로컬 Git에서 확인한 기준은 branch `research/production-v1-20261130`, commit `c78870f9127ef657a88f54751b6887bf5d3a5558`, tree `7bb1f7adbc0e3e8a8bf168a54df9b8781172e764`다. 기존 N00–N13, 14노드/59AC는 닫힌 epoch이고 다음 노드는 null이다. 기존 릴리스 판정은 고정 Cowling 범위의 PRODUCTION_READY_SCOPED이며, historical compatibility FAILED_STRICT_MIGRATION과 public redistribution BLOCKED_LICENSE_CLEARANCE를 별도 보존한다. [P00]

이번 산출물은 새 G00–G31의 계획이다. solver 구현·수치 캠페인·commit/push는 시행하지 않았다. 원전 읽기, 소규모 기호 검산, 계획 구조 검사는 수행했으며 아래에서 그 범위를 구별한다.

### 확인한 코드와 변경 이유

| 실제 파일/함수 | 현재 동작 | 확장 책임 |
|---|---|---|
| python_frontend/compose_eos/production_contract.py :: validate_request | ell=2, Gamma1=Gamma_eq, 0/1 jump, 양의 실수 Hz | 새 버전의 model/closure/spectrum 계약 |
| python_frontend/compose_cowling/_run_worker.py :: execute | CowlingSettings(ell=2), f/p1만 처리 | 일반 operator dispatch와 modes[] |
| python_frontend/compose_eos/mode_identity.py :: select_identity | target_nodes=0/1 | 복소 모드와 퇴화 부분공간의 추적 |
| fortran_eos/src/compose_eos_cowling_dvode.f90 :: radial_operator | 실수 2성분 Cowling ODE; native algebra는 ell>=2 인수를 받음 | metric과 constraint를 포함한 새 GR operator |
| python_frontend/compose_eos/stellar_cowling_tov_native.py :: solve_tov_contract | 양의 finite cutoff, vacuum_matching=False | 물리적 P=0 표면과 외부 진공 접합 |
| python_frontend/compose_cowling/run_contract.py | 실제 identity·commit-last 재시작, 고정 f/p1 결과 | 재사용하되 closure/BC/sheet/precision/operator identity 추가 |

public ell=2 제한과 내부 algebra의 ell 인수 지원은 같은 사실이 아니다. schema의 ell 제한을 해제하는 것만으로 물리식·경계조건·식별기가 일반화되지는 않는다. 소스별 SHA256은 실행 패킷의 repository_evidence.md에 보존한다. [P00]

## 2. full GR와 “일반적인 모든 mode”의 지원 계약

full GR는 여기서 지정한 평형에 대해 **계량 섭동과 물질 섭동을 함께 유지하는 선형 문제**를 뜻한다. 비선형 merger·포화·mode coupling까지 포함한 3+1 numerical relativity는 다른 관측량과 검증을 요구한다. 시간영역의 선형 Einstein–matter solver는 이번 계획 안에 포함한다.

“일반 모드”는 다음 네 요구를 합친다.

1. f,p1 고정 목록을 없애고 유한한 사용자 지정 ell/m·overtone·주파수 영역에서 모드 계열을 탐색한다.
2. 해당 물리모형의 radial/polar/axial 및 회전·물질 자유도를 operator 수준에서 표현한다.
3. 안정·불안정·중성 근과 퇴화·혼합 branch를 결과에서 보존한다.
4. discrete poles와 zero-frequency subspaces, continua, branch-cut/forced response를 다른 결과 class로 반환한다.

무한한 모든 overtone을 유한 계산으로 출력한다는 의미는 사용하지 않는다. asymptotically flat 문제의 Green 함수에는 장거리 potential에 의한 branch-cut/tail 기여가 존재할 수 있으므로, QNM 목록만으로 임의 초기값의 완전한 전개를 주장하지 않는다. [P08] 유한 contour 내부의 수치 root accounting도 별도의 조건부 진단이다. [P09]

### 물리·모드 행렬

| 모형/sector | 목표 계열 | 필요한 추가 입력/조건 | 책임 노드 |
|---|---|---|---|
| 구대칭 ell=0 | radial F,H_n; omega²<0 instability | GR constraint, adiabatic response, radial surface law | G05 |
| 구대칭 ell=1 polar | COM translation을 제외한 내부 dipole p/g/interface | exceptional equations와 COM 조건; dipole GW 없음 | G06 |
| 구대칭 ell=1 axial | angular momentum/rotation의 stationary 부문 | zero-frequency 분류 | G06,G08 |
| 구대칭 ell>=2 polar | f,p_n,g_n,interface,i; polar w_I/w_II | 동적인 metric, nonbarotropic response, outgoing BC | G07,G09–G13 |
| 구대칭 ell>=2 axial | axial w_I/w_II; stationary fluid subspace | Regge–Wheeler형 내부/외부 문제 | G08,G10–G13 |
| ultracompact 하위 모형 | trapped w | 적절한 compactness/potential; 일반 w와 구별 | G08,G12,G14 |
| 느린 회전 | r,inertial,axial/polar hybrids; splitting,CFS | 차수 일관된 background+operator, angular coupling | G20,G21 |
| 빠른 회전 | f/p/r/inertial/w의 2D descendants, quasi-radial | 2D 평형과 full metric PDE/NEP, m 고정, 실제 외부 다중극 | G22–G24 |
| 탄성 crust | torsional t_n, spheroidal shear, interface | relativistic shear law, traction/slip | G25 |
| 초유체 | ordinary/counter-moving 및 혼합 계열 | multi-current EOS, entrainment, superfluid region | G26 |
| 자기장/자기탄성 | Alfvén/fast/slow magnetosonic, magnetoelastic, QPO/continuum | 자기 평형, Maxwell·응력·외부 EM 조건 | G27 |
| 열·조성·반응·소산 | thermal/composition g, relaxation/overdamped/viscous 부문 | finite-T EOS, reaction/transport matrix, causal closure | G28 |
| 혼합 모형 | 위 계열의 hybrid/avoided crossing | 고정된 조합별 coupled action/stress/current/BC | G29,G30 |

구대칭 m-degeneracy, ell=0/1의 예외, 상대론적 barotropic inertial mode의 hybrid 성격을 각각 검사한다. ell=1 전체를 gauge로 없애거나 r-mode를 모든 모형에서 pure axial로 가정하지 않는다. [P03,P10] smooth barotrope의 Gamma1=Gamma_eq에서는 조성 buoyancy가 없으므로 해당 finite-frequency g-mode를 생성할 추가 물리가 필요하다. [P05]

## 3. 이론과 수치 방법의 선택

### 3.1 공통 식과 convention

signature (-,+,+,+), epsilon=총 에너지 밀도, P=압력, m=질량이다. SI에서는 epsilon[J/m³], P[Pa], r[m], t[s]를 사용한다.

$$
ds^2=-e^{2\Phi}c^2dt^2+e^{2\Lambda}dr^2+r^2d\Omega^2,\qquad
e^{-2\Lambda}=1-\frac{2Gm}{c^2r}.
$$

$$
m'=4\pi r^2\epsilon/c^2,\qquad
P'=-(\epsilon+P)\Phi',\qquad
\Phi'=\frac{G(m+4\pi r^3P/c^2)}
{c^2r^2(1-2Gm/(c^2r))}.
$$

각 물질 모형의 stress tensor와 보존식에 대해

$$
\delta G_{\mu\nu}=\frac{8\pi G}{c^4}\delta T_{\mu\nu},
\qquad \delta(\nabla_\mu T^{\mu\nu})=0
$$

를 일관되게 선형화한다. connection의 variation을 생략한 background-covariant divergence만으로 대체하지 않는다. 중심 regularity, 물질 interface, 움직이는 자유표면, metric 접합과 무한원 radiation 조건을 같은 문제에 포함한다.

시간/방위각 convention은 exp(-i omega t+i m phi), omega=omega_R+i omega_I다. 감쇠는 omega_I<0이고

$$
f_\infty=\omega_R/(2\pi),\qquad
\tau_A=-1/\omega_I,\qquad
\tau_E=-1/(2\omega_I),\qquad
\sigma_{\rm co}=\omega-m\Omega
$$

이다. tau는 감쇠율을 분해할 수 있을 때만 출력한다. 성장률에는 별도의 growth_time을 사용한다. 순수 중성·해석적으로 무감쇠인 경우와 imaginary part 미분해를 구별한다.

평형 EOS와 섭동 closure를 분리한다:

$$
\Gamma_1=\frac{n}{P}\left(\frac{\partial P}{\partial n}\right)_{s,x_A},
\qquad c_{s,\mathrm{pert}}^2=
c^2\frac{\Gamma_1P}{\epsilon+P}.
$$

여기서 s는 baryon당 entropy이며 위 식은 frozen s,x_A 경로다. beta-equilibrium background가 perturbation의 즉시 화학평형을 뜻하지 않는다. 반응·열·초유체를 켠 경우 새로운 constitutive law를 사용한다.

### 3.2 구대칭 주 경로

radial은 omega²에 대한 GR Sturm–Liouville BVP로 푼다. polar는 Detweiler–Lindblom의 비특이 4차 체계를 중심으로 하고 저주파에서는 cancellation을 피하는 다른 변수 chart를 연결한다. 1983 체계의 일부 고주파 내부 특이점과, 1985 체계를 그대로 낮은 omega에 쓸 때 생기는 algebraic cancellation을 다른 문제로 처리한다. [P01,P05]

axial nonzero-frequency sector는

$$
\frac{d^2Z_-}{dr_*^2}+
\left(\frac{\omega^2}{c^2}-V_-\right)Z_-=0,\quad
\frac{dr_*}{dr}=e^{\Lambda-\Phi},
$$

$$
V_-=e^{2\Phi}
\left[\frac{\ell(\ell+1)}{r^2}
-\frac{6Gm}{c^2r^3}
+\frac{4\pi G(\epsilon-P)}{c^4}\right]
$$

를 출발점으로 한다. 각 항의 차원은 m^-2다. 외부는 Regge–Wheeler/Zerilli equation과 접합한다. stellar axial/polar spectrum에 black-hole isospectrality를 강제로 적용하지 않는다.

무한원 외향 조건은

$$
Z\sim A_{\rm out}e^{+i\omega r_*/c}
+A_{\rm in}e^{-i\omega r_*/c},\qquad A_{\rm in}=0.
$$

omega_I<0이면 외향 QNM의 공간 진폭은 실수 r_*에서 증가한다. 주 방법은 exterior complex scaling/phase-function 또는 동등한 outgoing boundary map으로 하고, 독립 검산은 continued fraction 또는 별도 exterior discretization을 사용한다. 큰 실수 outer radius에서 단순 지수 fitting을 하는 것만으로 고감쇠 모드를 검증하지 않는다. [P04]

수치적인 내부 전파는 중심 Frobenius basis, phase별 integration, multiple shooting 또는 subspace propagation을 기본으로 한다. QR/SVD는 conditioning·residual에 유용하지만 그 norm을 holomorphic characteristic determinant로 사용할 수는 없다.

### 3.3 복소 근 탐색과 영역별 누락 점검

전역 finite-domain 탐색 → local polishing → 물리 residual → mode identity 순서를 따른다. real-axis sign change나 surface residual 하나로 complex QNM 전체를 탐색하지 않는다.

meromorphic D와 닫힌 contour Gamma에서

$$
\frac{1}{2\pi i}\oint_\Gamma\frac{D'(\omega)}{D(\omega)}d\omega
=N_Z-N_P.
$$

contour 위 영점/극, branch cut, normalization/chart poles와 omega=0 특이점을 명시적으로 관리한다. 역행렬 contour moment/Beyn 방법도 holomorphic 또는 정당하게 정리된 meromorphic operator에서 사용한다. [P09] “count가 3이므로 physical mode가 3개”라는 단계를 생략하지 않는다. gauge roots·chart poles·중복 multiplicity를 제거한 대응이 필요하다.

결과 상태는 COUNT_MATCHED_NUMERICALLY, SEARCH_INCOMPLETE, BOUNDARY_ROOT, SINGULARITY_UNCLASSIFIED를 구별한다. 숫자 count의 수렴은 엄밀한 전역 완비성 증명과 다르다. branch cut/continuum을 가로지르는 영역은 이 정수 판정에서 제외하고 별도 response로 다룬다.

mode label은 eigenfield, restoring-force content, adjoint/subspace overlap, continuation으로 식별한다. 일반 complex QNM의 label을 실수 W node 수 하나에 의존시키지 않는다. avoided crossing에서는 주파수 순서와 branch identity를 따로 보존한다.

### 3.4 회전 경로와 2026년 신규 원전

회전은 두 단계를 갖는다. G20/G21은 slow-rotation expansion의 배경·섭동 차수를 함께 고정하고 angular coupling을 수렴시킨다. G22/G23은 실제 2D stationary axisymmetric 평형과 비분리 선형 Einstein–matter operator를 사용한다. 후자는 m가 기본 sector이며 ell은 spherical-limit ancestor 또는 basis label이다.

2026-11-02 제출된 Gao–Shibata preprint는 Lorenz-gauge second-order action의 Ritz–Galerkin 이산화와 exterior complex scaling으로 빠른 균일회전 별의 복소 f,r,inertial,w 주파수를 계산하는 경로를 제시한다. [P18] 이를 G23의 우선 후보로 채택한다. 프로젝트 convention으로 변환한 schematic 계산식은

$$
(K_0-\omega K_1+\omega^2K_2)x=0
$$

이다. 원전의 exp(i sigma t+i m phi)에서 같은 m에 대해 sigma=-omega이므로 선형 항의 부호가 바뀐다. outgoing exp(+i omega r/c)의 complex ray r=r_b+s exp(i theta)에서는 Im(omega exp(i theta))>0가 감쇠 조건이다. 실제 boundary·물질응답이 omega에 의존하면 일반 nonlinear eigenproblem으로 처리한다. 여기의 K_i는 해당 원전 수치 행렬을 가져왔다는 뜻이 아니다.

그 preprint는 상세 formalism을 별도 in-preparation 논문으로 남긴다. 따라서 action·gauge fixing·움직이는 표면·complex continuation·spurious roots 제거는 G23에서 직접 유도·검증해야 한다. 원전의 발표 수치와 정성적 가능성을 구현 완료 근거로 바꾸지 않는다. 기존 Krueger–Kokkotas의 Hilbert-gauge 시간영역 계산은 독립 방법 비교에 사용한다. [P11] FFT peak만으로 모든 2D QNM의 발견·감쇠율·영역 완결성을 주장하지 않는다.

회전별의 외부 다중극은 같은 M,J의 Kerr 외부와 일반적으로 다르다. spherical Schwarzschild boundary map을 2D 회전에 그대로 적용하지 않는다. differential rotation의 corotation 영역도 별도 spectral class/연구 범위로 둔다.

### 3.5 선택한 아키텍처와 대안

**권고안:** 기존 EOS·provenance·배치 실행을 재사용하고 새 GR operator 계층을 추가한다. 1D frequency-domain solver를 최초 연구 릴리스로 완성한 뒤 2D 회전과 물질 모듈을 같은 model/result 계약에 연결한다.

| 대안 | 이점 | 이번 판단 |
|---|---|---|
| 기존 Cowling operator에 GR 보정항 | 일부 fluid frequency 탐색이 빠름 | w·radiation·계량 constraint를 완성하지 못하므로 주 해법으로 선택하지 않음 |
| 새 선형 GR operator + 기존 EOS/실행 기반 | 물리 경계를 명확히 두며 기존 검증 자산 재사용 | 선택 |
| 전면 nonlinear NR로 교체 | nonlinear dynamics와 안정성 검산 가능 | 초기 목표에 비해 비용이 크며, 약한 감쇠·희귀 모드의 전체 탐색은 별도 난점; 향후 독립 비교 수단 |

## 4. 소프트웨어 경계와 공개 동작

기존 compose-cowling v1 API를 그대로 두고 **제안 경로** python_frontend/compose_modes와 fortran_modes/src를 추가한다. 저장소에 이 경로가 이미 존재한다는 뜻은 아니다.

| 제안 구성 | 책임 |
|---|---|
| contracts.py, conventions.py | ModelSpec·ConventionSpec·CapabilityKey·입출력 상태 |
| material.py, background.py | 평형과 섭동 물성, 구대칭/2D 배경 adapter |
| operators.py 및 gr_radial/gr_dipole/gr_polar/gr_axial | sector별 물리 kernel과 constraint |
| gr_interfaces, gr_exterior, complex_propagator | phase matching·outgoing·basis 전파 |
| search.py, identity.py, error_budget.py | 유한 영역 탐색·label·오차의 분리 |
| response.py, timedomain | poles 외의 응답·continuum·tail·독립 진화 |
| rotation, elastic, multifluid, magnetic, dissipative | 고정 확장 노드가 소유하는 구성식과 operator |
| run.py, cli.py, provenance.py, campaign.py | 실제 실행·재시작·증거·자원 계측 |

공개 서명은 다음으로 통일한다.

~~~python
solve_background(model) -> Background
solve_spectrum(background, perturbation, spectral_domain, accuracy) -> SpectralResult
compute_response(background, source, boundary, frequency_domain) -> ResponseResult
track_family(results, path) -> BranchHistory
run_request(config, output_dir) -> RunResult
resume_run(run_dir) -> RunResult
~~~

수치 주 경로는 기존 Fortran 경험을 유지하고 complex 연산·선형대수 kernel을 새로 추가한다. C ABI는 real/imag buffer와 명시적 길이를 사용하여 Python 전달에서 complex ABI 가정을 줄인다. Python은 입력·결과·작업 관리를 맡는다. 고정밀 arithmetic과 독립 discretization은 참조/진단 경로로 사용하며 자동 backend fallback을 만들지 않는다. 2D 선형대수의 PETSc/SLEPc 등 추가 의존성은 G23의 실제 크기·sparse 구조 측정 뒤 고정한다.

### 요청과 결과의 내용

요청은 background symmetry, 물질/closure, rotation 또는 magnetic law, approximation order, ell/m 또는 coupled angular truncation, 진공/물질 외부, interface law, finite complex domains, branch sheet, excluded regions, accuracy와 resource cap을 포함한다.

SpectralResult는 다음을 분리한다.

- modes[]: complex omega의 real/imag, 물리 단위, signed frequency, 감쇠/성장 상태, mode_id, eigenfields, degeneracy/multiplicity, residuals.
- root_status / identity_status / accuracy_status: 존재하는 근의 label이 불명확해도 근 자체를 지우지 않는다.
- spectral_regions[]: 지정 영역과 sheet, known poles/cuts, count, recovered multiplicity, unresolved cells.
- zero_frequency_subspaces / continua / branch_cut_response: 이산 QNM와 다른 결과.
- error_budget: Re와 Im 각각의 측정된 성분, UNKNOWN 성분, 조건수와 model/approximation discrepancy.
- execution / provenance / capability: 과학 상태와 실행·source/build identity를 구분한다.

near-neutral imaginary part의 오차가 0을 포함하면 tau를 null로 두고 DAMPING_UNRESOLVED를 기록한다. 물리적으로 무감쇠인 ideal radial 부문은 ABSENT_BY_MODEL과 근거를 기록한다. null을 0 Hz 또는 무한히 정확한 0 damping으로 변환하지 않는다.

새 CLI는 기존 exit 의미를 재사용하도록 제안한다: 0은 요청된 결과 계약 충족, 2는 invalid/unsupported input, 3은 환경/실행 실패, 4는 scientific unresolved/partial domain. capability 목록 조회는 일반 정보 조회다. 자원 상한 도달은 coverage를 incomplete로 보존하고 결과를 완전한 탐색으로 표시하지 않는다. interrupt는 immutable attempt를 남기며 commit marker가 없는 결과를 resume에서 재사용하지 않는다.

## 5. 검증 행렬과 정확도 목표

아래 수치는 **제안 acceptance target**이며 관측된 성능이 아니다. 최초 G00 lock에서 고정하고 계산 결과를 통과시키기 위해 사후 완화하지 않는다. 외부 reference의 반올림·입력 재구성 오차는 별도 기록하고 비교 허용치를 사전에 max(자체 목표, reference uncertainty)로 정의한다. 저해상도 문헌 표 하나로 그보다 많은 자리수를 인증하지 않는다.

| 관측량/계열 | 초기 수치 목표 | 별도 필요 조건 |
|---|---|---|
| analytic/smooth background M,R | 상대 오차 1e-6 | metric·surface·interface residual 포함 |
| 1D isolated f,p,radial 및 일반 저차 유체 mode | u_f <= max(0.1 Hz,1e-4 abs(f)) | 독립 방법 비교, 동일 EOS/BC |
| 1D low-frequency g/interface | u_f <= max(1e-3 Hz,1e-4 abs(f)) | low/high chart overlap, buoyancy closure |
| resolved fluid damping/growth | u_Im/abs(Im omega) <= 1% | abs(Im omega)>5u_Im와 독립 BC/방법; tau 오차 전파 |
| axial/polar w | Re·Im 각각 상대 1e-3 | exterior scaling/continued fraction·basis 수렴 |
| 회전 2D real frequency | 첫 자체 수렴 목표 1e-3 | publication 비교는 원전의 1–2% 등 실제 정밀도와 분리 |
| 회전 2D damping/growth | 첫 resolved 목표 5% | artificial dissipation·외부경계·gauge residual 분리 |
| 탄성/초유체 대표 frequency | 상대 1e-3 | matching·물성·decoupling limits |
| continuum edges / 강제 응답 | 정해진 모델에서 edge 상대 1e-2 및 response 수렴 | 격자에 의존하는 개별 점을 mode로 인증하지 않음 |
| contour count | quadrature·basis 변화에서 정수 count와 multiplicity 안정 | meromorphy, poles/cuts, boundary separation 조건 |

오차 예산은 EOS/closure, background, center, surface, interface, interior discretization, exterior, root search, arithmetic, angular truncation, time-window를 해당 모형에 따라 분리한다. 상관관계를 모르는 항의 RSS 합을 자동 통계오차로 쓰지 않는다. 보수적인 합과 독립 비교를 보고하고, finite refinement estimate를 rigorous bound로 이름 붙이지 않는다. Cowling/full-GR, slow-rotation truncation, CFC/full-GR의 차이는 수치 roundoff와 별개다.

### 고정 benchmark cohort

총 32개 case specification B00–B31을 실행 패킷에 둔다. 핵심은 개수가 아니라 다음 반증 가능성이다.

| 범위 | 대표 문제와 반증하려는 오류 |
|---|---|
| B00–B03 | 단위/부호, pole가 있는 toy determinant, exact background, 문헌 radial polytrope |
| B04–B07 | radial instability, ell1 COM/physical 구분, smooth polar f/p_n, axial w |
| B08–B11 | polar w, trapped w 조건, stratified g, barotropic zero-frequency limit |
| B12–B15 | slow/rapid interface, 두 jump, self-bound surface |
| B16–B19 | low/high frequency chart, p overtone/ell sweep, close roots/avoided crossing, IVP/tail |
| B20–B23 | slow spin limits, r/inertial hybrid, rapid BU형 frequency, 복소 rotating QNM |
| B24–B27 | crust shear, two-fluid/entrainment, magnetic continuum, thermal/reaction dispersion |
| B28–B31 | coupled reductions, invalid/missing inputs, installed/resume, equal-accuracy performance |

처음 지원을 검증할 harmonic/overtone 표본은 spherical ell=0,1,2,3,4와 p1–p5, radial F/H1/H2, 존재하는 g1–g3, axial/polar의 낮은 w branch다. 코드의 입력 구조는 더 넓은 유한 목록을 허용하도록 만든다. 문헌 또는 특정 모형에 존재하지 않는 branch를 count를 맞추려고 생성하지 않는다. 검증하지 않은 ell/n은 새 요청의 convergence evidence를 요구한다.

G05 R2/C4에서 radial polytrope 원전의 density 정의, 모형 상수와 표의 rounding을 고정하고 G14는 그 fixture를 재사용하여 sector 간 독립 oracle을 통합한다. G10은 고정 frequency probes에서 outgoing subspace/DtN의 수렴을 검사하며, 실제 stellar-root의 exterior refinement 안정성은 G11/G16에서 검사한다. 실제 EOS·composition·surface가 없는 literature plot은 exact oracle로 승격하지 않는다. 2026 rotating preprint의 원자료/행렬이 공개되지 않았으면 해당 수치 재현만 BLOCKED_REFERENCE로 보존하고 2020 IVP와 자체 독립 방법을 사용한다.

## 6. 세 번의 유용한 릴리스와 조합 정책

**G19 / Spherical-GR:** radial·ell1·polar·axial, p_n/g_n/interface/w, unstable/neutral 및 finite-domain search accounting. 실제 진공 접합과 complex QNM accuracy를 검증한다.

**G24 / Rotating-GR:** slow/rapid rotation을 구별하고 검증한 rotation law·m·frequency window를 발표한다. full 2D eigenproblem과 IVP 비교를 포함하며 damping 미분해는 별도 상태다.

**G31 / General-Matter:** 탄성·초유체·자기·열/반응 모듈과 검증된 혼합 모형을 통합한다. 단독 모듈 통과를 조합의 통과로 추론하지 않는다.

고정 조합 등록부는 다음 8행이다: (C01) spherical perfect fluid/stratified, (C02) slow uniform rotation+stratification, (C03) rapid uniform rotation+perfect fluid, (C04) spherical elasticity+superfluid, (C05) axisymmetric magnetic+elastic normal fluid, (C06) spherical finite-T+reaction/two-fluid, (C07) differential rotation+perfect fluid/corotation, (C08) rotating magnetic superfluid/superconducting elastic thermal model.

C01–C06은 단계별 validation 목표다. C07은 선택한 differential law와 corotation 처리를 확인해야 한다. C08에는 vortex/flux-tube, pinning, mutual friction, electromagnetic exterior, transport 입력과 coupled constitutive law가 필요하다. 이 자료가 없으면 지원 경로를 registry에 남기고 BLOCKED_MODEL_INPUT으로 표시한다. 이 상태에서 “모든 조합 구현 완료”로 발표하지 않는다. C07/C08은 의미 없는 빈 플래그가 아니라 G29의 formulation+reduction+capability rejection 의무이며 실제 계산 지원으로의 승격은 별도 증거를 요구한다.

## 7. 유한 비증식 운영 규칙

새 epoch는 G00–G31 **32노드**, 노드당 AC 4개 **총 128개**, 노드당 이론 R10+코딩 C10 **총 640개 지침**으로 고정한다. 각 지침은 연구 수행 내용이며 640개의 독립 review gate나 빈 문서를 만들지 않는다. 기존 N-DAG에는 노드를 추가하지 않는다.

노드 상태는 PLANNED/READY/RUNNING/PASS_SCOPED/UNRESOLVED/BLOCKED_SOURCE/BLOCKED_MODEL_INPUT/BLOCKED_ENV/FAILED로 구별한다. READY는 선행 근거가 확보되었다는 뜻이다. 이번 계획의 모든 신규 과학 실행은 NOT_RUN이다.

한 노드 안에서 대안 비교와 수정은 허용하지만 자동으로 새로운 노드·감사 계층을 생성하지 않는다. 기존 claim을 바꾸는 발견은 원인을 해당 노드에 기록한다. 동일한 실패의 무변경 재시도는 최초+진단 retry 1회로 제한하고, 다른 수식·경계·방법에 근거한 수정은 그 노드의 예산 안에서 수행한다.

검증은 실제 산출물에 대한 주 검증 1회와 위험이 있는 경우 독립 검토 1회로 끝낸다. resolved finding은 닫는다. 실패한 하나의 shooting 또는 contour 경로로 mode의 부재나 이론적 no-go를 주장하지 않는다.

### 수치 실행 예산의 초기 제안

| 프로필 | 용도 | campaign당 상한 |
|---|---|---|
| L | 단위/기호/toy/구조 | 10분, 2 processes, 2 GiB |
| S | 1D GR 및 구대칭 검증 | 2 wall-hours, 64 cases, 200000 operator evaluations, 2 processes |
| R | 2D 회전 | 8 wall-hours, 18 jobs, 3개 resolution, 2 processes |
| M | coupling/response | 24 wall-hours, 18 jobs, 3개 resolution, 2 processes |

메모리 상한은 S=8 GiB, R/M=24 GiB를 제안하되 G00 preflight에서 현재 MemAvailable의 50%보다 크면 실행하지 않고 BLOCKED_RESOURCE로 보존한다. BLAS/OpenMP는 worker당 1 thread로 시작한다. precision escalation은 binary64→최소 80자리 reference까지 사전 지정한 3수준, contour subdivision depth<=12와 총 평가 cap을 함께 둔다. cap을 넘기면 미해결 cell을 보존하며 탐색 완료로 판정하지 않는다.

이것은 benchmark 실행의 상한이며 개발 전체가 2시간/8시간 안에 끝난다는 일정 약속이 아니다. G23·G27·G29는 새로운 유도와 독립 구현을 포함하는 연구 단위다. 실제 총 개발 기간은 첫 spherical vertical slice의 작업량과 물성/원자료 확보 뒤 추정한다. 무거운 계산을 이 계획 작성 중 시작하지 않는다.

각 노드의 최초 검증 campaign과 근거 있는 repair campaign 1회를 기본 예산으로 잡고, 추가 계산이 필요하면 원래 node에서 이유·입력·상한을 갱신한 명시적 재개 단위로 둔다. graph는 변하지 않는다. G31에서 모든 actual disposition을 보존해 epoch를 닫을 수 있으나 mandatory physical claim이 미해결이면 전체 업그레이드 완료 상태는 PARTIAL/UNRESOLVED다. 문서상 종료를 과학적 성공으로 바꾸지 않는다.

## 8. 실행 준비와 첫 작업

이번 패킷의 먼저 실행할 수 있는 명령은 `python3 validate_plan.py`다. 이는 DAG/ID/단계/근거 연결을 검사하며 solver를 실행하지 않는다. `python3 validate_plan.py --next`는 G00을 제안한다.

실제 개발을 시작하는 요청에서는 다음을 G00 안에서 수행한다.

1. production source SHA와 로컬 작업상태를 다시 확인한다.
2. 계획과 baseline를 새 branch `research/full-gr-modes-v1-20261201`의 `specs/full_gr`, `docs/full_gr`에 가져온다. branch 이름은 제안이며 아직 만들지 않았다.
3. DAG/모형/accuracy/resource lock을 생성하고, 기존 N13 근거를 source-local 재사용 목록으로 연결한다.
4. 사용자의 로컬 머신에서 격리 worktree를 만들고 G00의 focused 검사만 실행한다.
5. 이후 요청 단위마다 dependency가 준비된 원래 노드 하나를 수행한다.

push는 실제 실행 요청에서 허용된 범위에 맞춰 수행한다. 원격 SHA readback·필수 evidence backup 확인 뒤 그 작업에서 만든 worktree와 중복 임시 파일만 정리한다. 현재 남아 있는 unrelated worktree나 유일한 backup을 삭제하지 않는다.

### Review focus — 다섯 가지 구체 위험과 책임

1. finite-pressure cutoff가 진공으로 잘못 승격됨: G03/G10.
2. outgoing 부호·매우 작은 Im omega 오류: G01/G10/G16.
3. ell1/zero-frequency/gauge 부문을 잘못 제거함: G06/G12.
4. SVD norm·chart poles·continuum으로 허위 count를 만듦: G11/G15.
5. GR component 단독 검증을 arbitrary coupled model로 승격함: G29/G30/G31.

## 9. 이번에 실제로 확인한 것

- repository baseline와 코드 제한: 로컬 Git/원격 readback 및 파일 읽기로 확인.
- 문헌 근거: 원 논문과 공식 source 중심으로 확인. 참고문헌 표에 본문 확인 범위와 후보/미확보 자료를 구별.
- Wolfram 기호 sanity check: exp(-i omega t)의 abs²=exp(2 omega_I t), outgoing factor 제거 후 y''+2i omega y'/c-Vy=0, Schwarzschild dr*/dr=(1-2GM/(c²r))^-1, 두 영점·한 극을 가진 rational toy의 winding=1을 계산. 이것은 부호·대수 검산이며 실제 GR spectrum 검증이 아니다.
- 계획 파일 구조 검사: 32노드, AC128, R320/C320, dependency acyclicity와 상태 일관성을 검사한 결과를 validation.json에 보존.
- 새 GR solver·물성 module·수치 accuracy·performance: NOT_RUN.

## 10. 원전과 근거

문헌의 수치값을 계획의 측정 결과로 사용하지 않았다. 아래의 역할은 구현과 benchmark 선택을 위한 근거다.

| ID | 원전/소스 | 채택하는 범위 |
|---|---|---|
| P00 | [현재 production 가이드](https://github.com/cosmosapjw-quantum/NS_Cowling/blob/c78870f9127ef657a88f54751b6887bf5d3a5558/docs/production/RESEARCH_SOLVER_USER_GUIDE.md), [상태](https://github.com/cosmosapjw-quantum/NS_Cowling/blob/c78870f9127ef657a88f54751b6887bf5d3a5558/specs/production/dag_status.json) | 현재 구현 범위·실패·provenance; 새 GR 근거 아님 |
| P01 | [Detweiler & Lindblom 1985, ApJ292,12](https://adsabs.harvard.edu/pdf/1985ApJ...292...12D) | 비특이 polar 4차식과 중심 series; 원PDF 우선 |
| P02 | [Kokkotas & Ruoff 2001](https://arxiv.org/pdf/gr-qc/0011093) | radial 방정식과 Appendix polytrope 표; density 정의 고정 |
| P03 | [Campolattaro & Thorne 1970](https://adsabs.harvard.edu/pdf/1970ApJ...159..847C) | ell1 내부 유체 dipole와 비복사 부문 |
| P04 | [Andersson, Kokkotas & Schutz 1995](https://arxiv.org/abs/gr-qc/9503014) | complex-coordinate outgoing 처리; 표의 상세 전사 별도 필요 |
| P05 | [Krueger, Ho & Andersson 2015](https://arxiv.org/pdf/1402.5656) | stratification·low-frequency chart·crust; Appendix B |
| P06 | [Tonetto & Lugones 2020](https://arxiv.org/pdf/2003.01259) | slow/rapid interface 조건; finite-rate 일반화 근거로 확대하지 않음 |
| P07 | [Chandrasekhar & Ferrari 1991](https://doi.org/10.1098/rspa.1991.0016), [Kokkotas 1994](https://doi.org/10.1093/mnras/268.4.1015) | axial scattering/w mode; 상세 계수 전사는 실행 노드에서 원PDF 재확인 |
| P08 | [Ching et al. 1995](https://doi.org/10.1103/PhysRevD.52.2118), [1996](https://doi.org/10.1103/PhysRevD.54.3778) | tail/branch cut 및 QNM expansion의 조건 |
| P09 | [Beyn 2012, publisher](https://doi.org/10.1016/j.laa.2011.03.030) | holomorphic NEP의 contour moment; stellar completeness 증명 아님 |
| P10 | [Lockitch, Andersson & Friedman 2001](https://arxiv.org/abs/gr-qc/0008019), [2003](https://arxiv.org/pdf/gr-qc/0210102) | relativistic rotational hybrids·slow-rotation benchmark |
| P11 | [Krueger & Kokkotas 2020](https://arxiv.org/pdf/2008.04127) | 빠른 회전의 full-spacetime IVP; gauge/outer-boundary 한계도 보존 |
| P12 | [Samuelsson & Andersson 2009](https://arxiv.org/pdf/0903.2437) | full GR axial elastic+superfluid; 약한 damping 미분해를 명시 |
| P13 | [Gualtieri et al. 2014](https://arxiv.org/pdf/1404.7512) | finite-T superfluid QNM와 ordinary/counter-moving 혼합 |
| P14 | [Gabler et al. 2012](https://arxiv.org/pdf/1109.6233) | magnetoelastic continuum/QPO의 Cowling 비교; full-GR oracle 아님 |
| P15 | [Zhao et al. 2025](https://arxiv.org/pdf/2504.12230) | chemical relaxation/complex response; 원전의 fullGR와 Cowling 범위 구별 |
| P16 | [Redondo-Yuste 2025](https://arxiv.org/pdf/2411.16841v2) | causal dissipative spherical perturbation formalism; 일반 실측 spectrum 근거 아님 |
| P17 | [Einstein Toolkit Hydro_RNSID](https://einsteintoolkit.org/thornguide/EinsteinInitialData/Hydro_RNSID/documentation.html) | rotating equilibrium adapter 후보; QNM solver 아님 |
| P18 | [Gao & Shibata, arXiv:2611.03986v1](https://arxiv.org/pdf/2611.03986) | 2026-11-02 preprint의 2D QEP+complex scaling 후보; 상세 formalism/원자료 공개 여부 미해결 |
| P19 | [Allen et al. 1998](https://arxiv.org/abs/gr-qc/9704023) | 구대칭 독립 Einstein–fluid 시간진화 |
| P20 | [Andersson & Kokkotas 1998](https://arxiv.org/pdf/gr-qc/9711088) | full-GR f/p/w 표 비교 후보; 동일 EOS 재구성이 선행 |

새로운 이론적 성과, 모든 물리 조합의 완비성, 수치 benchmark 통과 또는 public package 배포 가능성을 이 계획만으로 주장하지 않는다. 각 노드의 상세 R/C 지침과 4개 AC는 Implementation Plan과 dag_lock.json이 소유한다.
