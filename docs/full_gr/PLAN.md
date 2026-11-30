# NS_Cowling Full-GR General-Mode Solver Implementation Plan

> **For agentic workers:** 사용 가능한 작업별 실행 절차로 원래 노드를 수행한다. 각 노드의 R1–R10/C1–C10은 실제 연구 지침이며 새로운 노드나 검토 계층을 생성하지 않는다.

**Goal:** 지정된 별의 평형·물질 모형에서 full GR 선형 spectrum과 일반 mode/response를 재현 가능하게 계산한다.

**Architecture:** 기존 EOS·provenance·실행 기반을 재사용하고 구대칭 GR sector, complex spectrum, 2D rotation, coupled matter operator를 추가한다. 과학 지원은 고정 capability와 실제 evidence 단위로 판정한다.

**Tech Stack:** Fortran numerical kernels, Python orchestration/reference, complex linear algebra, explicit C ABI; 2D sparse eigensolver는 G23에서 실제 크기와 license를 확인하여 선택.

**Spec:** 이 문서의 Part I가 설계 명세이며 실행 패킷의 SPEC.md와 동일하다.

**Plan status:** PROPOSED. 모든 신규 GR 구현·과학 AC: NOT_RUN.

# Part I. 설계 명세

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


# Part II. 고정 DAG와 실행 순서

```mermaid
flowchart TD
  A["G00–G03 기준·물질·배경"] --> B["G04–G10 GR sector·접합·외부"]
  B --> C["G11–G13 복소 spectrum·식별"]
  B --> D["G14–G16 독립 검증·오차"]
  C --> D
  D --> E["G17–G19 API·구대칭 릴리스"]
  B --> F["G20–G24 회전 배경·spectrum"]
  C --> F
  B --> G["G25–G28 물질 확장"]
  F --> H["G29–G30 조합·다중물리 검증"]
  G --> H
  E --> I["G31 통합 릴리스"]
  F --> I
  H --> I
```

위 그림은 기능군 개요다. 아래 dependency 표와 dag_lock.json이 정확한 노드 간 DAG를 정의한다.

노드 32개 / edge 95개 / AC 128개 / 이론 지침 320개 / 코딩 지침 320개.

| 노드 | 작업 단위 | 직접 선행 | 수치 프로필 |
|---|---|---|---|
| G00 | 기준 버전·지원 범위·유한 실행 명세 고정 | 없음 | L |
| G01 | 단위·시간·조화함수·gauge와 물리적 모드 계약 | G00 | L |
| G02 | EOS와 섭동 물질응답의 분리 | G01 | S |
| G03 | 진공 표면·다중 상경계를 갖는 구대칭 GR 배경 | G02 | S |
| G04 | 공변 선형화와 GR 방정식 계약 | G01, G02, G03 | L |
| G05 | Radial ell=0 안정성·전 overtone BVP | G04 | S |
| G06 | Exceptional ell=1과 zero-frequency sector | G04 | S |
| G07 | Polar full-GR fluid–spacetime operator | G04 | S |
| G08 | Axial GR spacetime 및 stationary-fluid sector | G04 | S |
| G09 | 물질 계면·다중 density jump의 GR matching | G03, G04 | S |
| G10 | Vacuum exterior와 outgoing Dirichlet-to-Neumann map | G03, G04 | S |
| G11 | 복소 고유치 엔진과 유한영역 root accounting | G07, G08, G10 | S |
| G12 | 저주파·고 overtone·conditioning 공통 처리 | G05, G06, G07, G08, G09, G10, G11 | S |
| G13 | Mode identity·branch continuation·분류 불확실성 | G11, G12 | S |
| G14 | 독립 benchmark·reference oracle | G05, G06, G07, G08, G09, G10, G11 | S |
| G15 | 독립 시간영역·응답·late-time tail 검증 | G07, G08, G09, G10 | S |
| G16 | 복소 고유주파수의 통합 오차 예산 | G12, G13, G14, G15 | S |
| G17 | 일반 스펙트럼 API·재개·빌드 계약 | G00, G11, G13 | S |
| G18 | 유한 검증 캠페인·정확도 일치 성능 측정 | G16, G17 | S |
| G19 | 구대칭 full-GR 연구용 릴리스 | G16, G17, G18 | S |
| G20 | 느린 회전 배경과 근사차수 | G03, G04 | S |
| G21 | 회전 coupling·r/inertial 모드·CFS 진단 | G12, G13, G20 | S |
| G22 | 빠른 회전 2D 정상 배경 | G02, G03, G20 | R |
| G23 | 빠른 회전 full GR 2D spectrum과 독립 PDE 검산 | G04, G10, G11, G15, G21, G22 | R |
| G24 | 회전 solver 독립 검증과 release | G16, G17, G21, G23 | R |
| G25 | 상대론적 탄성 crust와 전단 모드 | G02, G04, G09, G12 | S |
| G26 | 초유체 다중 current와 counter-moving 모드 | G02, G04, G09, G12 | S |
| G27 | 자기 평형·full GR magnetoelastic spectrum | G22, G23, G25 | M |
| G28 | 유한 온도·반응·상전환률·인과적 소산 | G02, G04, G09, G26 | S |
| G29 | 고정 multiphysics 조합행렬과 호환성 | G21, G23, G25, G26, G27, G28 | M |
| G30 | Multiphysics 독립 검증과 지원범위 인증 | G14, G16, G24, G29 | M |
| G31 | 일반 mode capability 통합 릴리스와 유한 epoch 종료 | G19, G24, G30 | M |

# Part III. 노드별 명세와 R1–R10 / C1–C10

각 항목은 실행할 지침이다. 체크되지 않은 지침과 NOT_RUN AC를 통과 근거로 사용할 수 없다.

## G00. 기준 버전·지원 범위·유한 실행 명세 고정

**선행:** 없음 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** L

**목표:** 종료된 production-v1를 보존하고 full-GR 확장의 새 epoch, 지원 모델, 결과 의미와 유한 DAG를 독립적으로 고정한다.

**이론 산출물:** 배경·물질 closure·섭동 차수·대칭·경계조건·스펙트럼 영역을 인자로 갖는 capability 명세와 기존 Cowling 결과의 정확한 포함 관계.

**제안 파일 책임:**

- `specs/full_gr/baseline.json`
- `specs/full_gr/dag_lock.json`
- `specs/full_gr/capabilities.json`
- `docs/full_gr/SCOPE.md`
- `python_frontend/tests/full_gr/test_g00_acceptance.py`

**소비/생산 interface:**

- exports: `BaselineIdentity(commit,tree,source_sha256,qualified_claims,known_failures)`
- exports: `CapabilityKey(background,matter,closure,sector,approximation,boundary,spectral_domain)`

**수용 조건:**

- **AC-G00-01 [NOT_RUN]** — production-v1 HEAD·tree 및 재사용 파일의 실제 byte identity를 기록하고 59개 PASS_SCOPED의 한정 범위, FAILED_STRICT_MIGRATION, BLOCKED_LICENSE_CLEARANCE를 각각 보존한다.
- **AC-G00-02 [NOT_RUN]** — full GR를 지정 평형의 선형 Einstein–matter 섭동으로 정의하고 arbitrary nonlinear NR 또는 미검증 물질 조합과 구별하는 지원 행렬을 확정한다.
- **AC-G00-03 [NOT_RUN]** — G00–G31의 고정 32노드, 각 4개 AC, 각 R/C 10지침, 선행 의존성, 자원 상한·중단·재개 규칙을 기계적으로 검사하여 cycle·missing dependency·자동노드추가가 없다.
- **AC-G00-04 [NOT_RUN]** — 모든 신규 과학 실행 상태가 NOT_RUN이며 기존 PASS를 새 GR claim에 복사하지 않는 실행 인계 패킷을 만들고 독립 재개자가 첫 명령과 입력·출력을 식별할 수 있다.

### G00 이론 연구 10단계

- [ ] **R1** 전역 '모든 mode'를 모델·대칭·복소 주파수 영역이 주어진 해 집합 문제로 정식화하고, 사용자 목표의 radial/polar/axial 및 회전·물질 확장 전체를 capability 행렬에 유지한다.
- [ ] **R2** c78870f9의 user guide, release manifest, DAG, EOS closure·표면·mode identity 계약을 읽고 실제 재사용 가능한 주장과 역사적 실패를 원래 근거에 연결한다.
- [ ] **R3** 정적 구대칭, 선형 차수, non-Cowling metric dynamics, 회전 근사 차수, 물질 구성, exterior prescription의 서로 다른 가정을 별도 축으로 적는다.
- [ ] **R4** 기존 Cowling 확장, 독립 GR kernel, 전면 재작성의 세 경로를 비교하고 EOS·실행기록 재사용과 독립 GR operator를 결합하는 경로를 선택하는 이유를 기록한다.
- [ ] **R5** Model→Background→LinearOperator→BoundaryProblem→SpectralResult의 사상을 정의하고 두 계산이 같은 물리 문제인지를 판정할 최소 동치 조건을 도출한다.
- [ ] **R6** full GR, mode existence, root identification, finite-domain count, release-ready의 용어가 서로를 함의하지 않는 반례를 검사하고 각 주장에 필요한 증거를 분리한다.
- [ ] **R7** 고정 DAG의 위상정렬과 capability 조합표를 유한 검사하고, 이 구조 검사를 물리 이론 검증으로 표시하지 않는다.
- [ ] **R8** spherical core는 구현 가능한 확정 경로, 회전·다중물질은 명시적인 조건부 개발 경로로 채택하되 어느 것도 현재 지원됨으로 발표하지 않는다.
- [ ] **R9** 이론 변수·단위·근사·BC·result class를 code schema 필드와 연결하는 추적표를 작성하여 후속 노드가 새 물리 선택을 숨겨서 만들지 않게 한다.
- [ ] **R10** 원래 epoch의 종료 상태와 새 epoch 입력을 함께 보존하고 G01/G02 등 준비된 노드만 재개 대상으로 제시한다.

### G00 코딩 연구 10단계

- [ ] **C1** production-v1 local/origin SHA를 읽어 일치 여부를 확인하고 사용자 변경·기존 worktree를 식별한 뒤 새 작업 branch의 기준을 고정한다.
- [ ] **C2** production_contract.validate_request, _run_worker.execute, mode_identity.select_identity, native radial_operator와 TOV 표면계약의 실제 제한을 파일·함수에 매핑한다.
- [ ] **C3** 기존 compose-cowling v1과 새 compose-modes 계약을 버전 분리하며 단위·복소수·physics identity와 결과 상태의 공통 표현을 설계한다.
- [ ] **C4** 노드별 CPU/wall/memory·worker 상한, 저장 체크포인트, 변경 근거 없는 동일 실패의 재시도 제한을 고정 DAG에 기록한다.
- [ ] **C5** baseline·capabilities·DAG·첫 노드 실행 패킷과 구조 검사기를 작성하며 수치 kernel scaffold를 구현완료로 세지 않는다.
- [ ] **C6** 누락 dependency, cycle, duplicate AC, R/C 단계 누락, 자동추가 node를 거부하는 최소 구조 검사를 실제 실행하고 명령·exit를 남긴다.
- [ ] **C7** 기존 ell2·barotrope·finite-cutoff·one-jump 사례가 새 exact-surface/GR/일반mode capability로 잘못 승격되지 않는 claim mapping을 점검한다.
- [ ] **C8** 재사용되는 source identity와 새 계획 identity의 차이를 기록하고 이미 검증된 미변경 수치 캠페인을 단순 불안 때문에 재실행하지 않는다.
- [ ] **C9** 한 차례 bounded 검토에서 scope 누락, 순환 의존성, physics와 실행 상태 혼동만 확인하고 발견된 실제 결함을 같은 노드 안에서 고친다.
- [ ] **C10** 검증된 plan 파일·원본 SHA·준비 노드·남은 조건부 선택을 보존하고 commit/push는 해당 실행 요청의 승인 범위에 따라 수행한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_g00_acceptance.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 새 물리 범위·AC를 실행 중 자동 추가하지 않는다. 확인 불가한 입력 identity는 BLOCKED_SOURCE로 보존한다. 계획 구조 통과가 과학 PASS를 발생시키지 않는다.

**원전/입력:**

- repo:c78870f9127ef657a88f54751b6887bf5d3a5558:specs/production/dag_status.json
- repo:c78870f9127ef657a88f54751b6887bf5d3a5558:docs/production/RESEARCH_SOLVER_USER_GUIDE.md
- repo:c78870f9127ef657a88f54751b6887bf5d3a5558:docs/production/RELEASE_CLAIMS_AND_LIMITS.md

## G01. 단위·시간·조화함수·gauge와 물리적 모드 계약

**선행:** G00 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** L

**목표:** 모든 solver가 공유하는 좌표·단위·복소 주파수·sector 정의와 물리적 동등성 기준을 고정한다.

**이론 산출물:** CONVENTIONS.md 및 source-to-code 식 사전; exp(-i omega t+i m phi), omega_I<0 감쇠, infinity-normalized time, ell=0/1 예외의 명시적 계약.

**제안 파일 책임:**

- `docs/full_gr/CONVENTIONS.md`
- `specs/full_gr/conventions.json`
- `python_frontend/compose_modes/conventions.py`
- `python_frontend/tests/full_gr/test_conventions.py`

**소비/생산 interface:**

- consumes: `G00 SourceBaseline`
- consumes: `원전별 harmonic/time/metric convention`
- produces: `ConventionSpec`
- produces: `to_dimensionless_omega(omega_rad_s, mass_kg)`
- produces: `convert_mode_convention(mode, source_spec, target_spec)`

**수용 조건:**

- **AC-G01-01 [NOT_RUN]** — SI↔기하단위, Hz↔rad/s, GM/c^3 스케일, amplitude↔energy damping-time 변환이 독립 hand calculation 및 round-trip 오차 5e-14 이내로 일치한다.
- **AC-G01-02 [NOT_RUN]** — exp(-i omega t)에서 omega_I<0 감쇠 및 outward exp(+i omega r*/c)를 확인하고, source의 exp(+i omega t) 결과를 전체 위상·공액 관계와 함께 변환한다.
- **AC-G01-03 [NOT_RUN]** — ell=0 radial, ell=1 dipole/rotation, ell>=2 polar/axial, 회전 m-coupled sector가 서로 다른 유효 방정식으로 dispatch되고 잘못된 조합은 명시적으로 거절된다.
- **AC-G01-04 [NOT_RUN]** — 복소 omega, signed pattern frequency, damping/growth/neutral/unresolved 상태가 JSON에서 round-trip되며 null·0·무한대·미수행을 혼동하지 않는다.

### G01 이론 연구 10단계

- [ ] **R1** full GR를 지정 평형에 대한 선형 Einstein–matter 문제로 정의하고, nonlinear NR·회전차수·물질 closure를 별도 model field로 둔다.
- [ ] **R2** Detweiler–Lindblom, radial, axial, rotating 원전의 signature·e^{±i omega t}·구면조화함수 정규화·rho 의미를 한 표에 대조한다.
- [ ] **R3** epsilon[J/m^3], P[Pa], m[kg], r[m], t[s], baryon number density와 mass density를 구별하고, eta=GM omega/c^3의 무차원성을 확인한다.
- [ ] **R4** Regge–Wheeler gauge와 gauge-invariant 진단량의 역할을 비교하고, 주 formulation과 독립 검증량을 선택한다. gauge fixing을 물리적 자유도 삭제와 구분한다.
- [ ] **R5** exp(-i omega t)의 진폭·에너지 시간, corotating sigma=omega-m Omega, outgoing 공간 위상을 직접 유도해 모든 부호를 연결한다.
- [ ] **R6** 원전 convention 변환 뒤 같은 물리 해의 스트레스·계량·flux가 유지되는지 독립 수식으로 검사한다. 고유벡터 전체 위상 변화는 동등한 해로 취급한다.
- [ ] **R7** 평면 outgoing wave, 복소 감쇠 oscillator, zero-frequency translation의 최소 기호 예제로 변환을 검사한다. 이 계산은 stellar mode 검증과 구별한다.
- [ ] **R8** 선형식의 gauge mode, physical neutral subspace, radiative mode를 판정하는 정의를 채택하고 ell=1 전체를 gauge로 삭제하는 규칙을 배제한다.
- [ ] **R9** 각 방정식에 원전 식 번호·프로젝트 기호·코드 변수·차원·적용 sector를 연결한 사전을 작성한다.
- [ ] **R10** 확정 convention 버전과 변환 근거를 보존하고, G02–G04에는 같은 버전만 전달한다. 이후 convention 변경은 영향을 받는 결과만 무효화한다.

### G01 코딩 연구 10단계

- [ ] **C1** 기존 N01 단위 변환을 읽고 재사용 가능한 상수·변환과 Cowling 전용 convention을 구별한다. 기존 출력 schema는 그대로 보존한다.
- [ ] **C2** 새 ConventionSpec에서 signature, time_phase, frequency_unit, frame, harmonic_normalization, density_kind를 강타입 필드로 정의한다.
- [ ] **C3** 내부 계산은 모델별 dimensionless scale을 쓰되 입출력은 명시적 SI와 complex real/imag pair를 사용한다. 크기를 잃는 조기 abs 또는 실수 캐스팅을 금지한다.
- [ ] **C4** 외부 GR 계산 없이 수행할 단위·부호·직렬화 테스트를 먼저 배치하고, G04 operator 입력에 convention hash를 전달한다.
- [ ] **C5** to_dimensionless_omega와 convert_mode_convention을 구현하고 양·음 real frequency와 damping/growth branch를 모두 보존한다.
- [ ] **C6** wrong sign, 2pi 누락, rho↔epsilon 혼용, invalid ell/m, NaN/Inf, null-to-zero 변환을 각각 검출하는 실패 테스트를 먼저 확인한 뒤 통과시킨다.
- [ ] **C7** analytic oscillator와 outgoing wave에서 시간 감쇠와 경계 flux의 방향을 함께 검사한다. source convention을 뒤집으면 검사가 실제로 실패해야 한다.
- [ ] **C8** 극소 imaginary part·큰 overtone frequency·단위 왕복의 roundoff를 측정하고 imaginary component가 실수부에 묻혀 소실되지 않는지 확인한다.
- [ ] **C9** 변환 표와 코드의 가장 위험한 c, G, 2pi, amplitude/energy 두 배 계수를 한 번 독립 검토한다.
- [ ] **C10** 변환식·입력 예시·실행 로그·허용 오차를 node record에 보존하고, 어떤 stellar spectrum도 아직 계산하지 않았음을 유지한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_conventions.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 원전 convention이 확인되지 않으면 그 fixture만 BLOCKED_SOURCE로 둔다. 다른 원전의 부호를 추측해 복사하지 않는다.

**원전/입력:**

- https://adsabs.harvard.edu/pdf/1985ApJ...292...12D
- https://arxiv.org/pdf/gr-qc/0011093
- https://arxiv.org/pdf/2008.04127

## G02. EOS와 섭동 물질응답의 분리

**선행:** G01 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** 평형 EOS와 frozen/equilibrated perturbation response를 분리하여 g-mode와 이후 다중물리 입력을 정의한다.

**이론 산출물:** epsilon(n,s,x_A), P 및 미분 응답의 계약; Gamma_eq와 Gamma1의 의미, causal/stable domain, phase-side·source provenance.

**제안 파일 책임:**

- `docs/full_gr/MATTER_CLOSURE.md`
- `specs/full_gr/material.schema.json`
- `python_frontend/compose_modes/material.py`
- `fortran_modes/src/material_contract.f90`
- `python_frontend/tests/full_gr/test_material.py`

**소비/생산 interface:**

- consumes: `ConventionSpec`
- consumes: `기존 source-locked EOS representation과 one-sided provider`
- produces: `MaterialModel`
- produces: `equilibrium_state(n_b, entropy, composition, side)`
- produces: `perturbation_response(state, closure, omega)`
- produces: `validate_material_domain(model)`

**수용 조건:**

- **AC-G02-01 [NOT_RUN]** — analytic thermodynamic fixtures에서 P=n(∂epsilon/∂n)_{s,x}-epsilon 및 응답 Jacobian을 독립 미분과 비교하고 상대차 1e-8 또는 명시된 roundoff floor 이하로 확인한다.
- **AC-G02-02 [NOT_RUN]** — 동일 평형에서 Gamma1=Gamma_eq와 frozen-composition closure가 구별되고, 누락된 composition derivative를 equilibrium derivative로 자동 대체하지 않는다.
- **AC-G02-03 [NOT_RUN]** — 각 phase의 thermodynamic/causal 허용영역 및 one-sided jump query를 검증한다. 무한 sound speed의 analytic fixture는 geometry-only로 표지한다.
- **AC-G02-04 [NOT_RUN]** — closure·미분표·단위·phase-side·반응모델의 identity가 결과와 재시작 키에 보존되고, 필요한 입력이 없으면 INPUT_UNDERSPECIFIED를 반환한다.

### G02 이론 연구 10단계

- [ ] **R1** 평형 epsilon(P)와 섭동의 독립 열역학 변수 n_b,s,x_A를 정의하고 이번 노드에서는 conservative frozen/equilibrated endpoint를 완성한다.
- [ ] **R2** 현재 EOS representation·N02 derivative 계약과 Krueger–Ho–Andersson의 stratification 정의를 읽어 어느 미분을 실제로 재사용할 수 있는지 표시한다.
- [ ] **R3** s를 baryon당 entropy로 정의하고 Delta s=Delta x_A=0인 경로에서 Delta epsilon=(epsilon+P)Delta n/n 및 Gamma1=n/P(∂P/∂n)_{s,x}를 도출한다.
- [ ] **R4** 직접 analytic EOS, 미분을 포함한 table, thermodynamically consistent interpolant를 비교한다. 미분 자료가 부족한 입력은 별도 model choice를 요구하는 것으로 명시한다.
- [ ] **R5** c_s,pert²=c² Gamma1 P/(epsilon+P), equilibrium response 및 Schwarzschild discriminant의 관계를 같은 부호·좌표로 유도한다.
- [ ] **R6** causal speed와 compressibility, frozen/equilibrium 일치 극한, Maxwell 양측 값의 정의를 검사한다. barotrope smooth limit의 buoyancy 소멸을 확인한다.
- [ ] **R7** 한 analytic two-parameter EOS에서 직접 미분·finite difference·projected derivative를 비교하고 인위적인 interpolation wiggle이 buoyancy로 오인되는 사례를 구성한다.
- [ ] **R8** 데이터만으로 결정되는 응답과 새로운 미시물리 가정을 요구하는 응답을 분리한다. beta-equilibrium background로 frozen perturbation을 부정하지 않는다.
- [ ] **R9** 입력별 사용 가능한 derivative tensor, positivity domain, phase-side와 closure 이름을 MaterialModel 계약으로 넘긴다.
- [ ] **R10** 실제 확보된 EOS/미분 source와 미확보 물성 항목을 보존한다. 열·초유체·자기 응답의 새 식은 G25–G28의 지정 책임으로 남긴다.

### G02 코딩 연구 10단계

- [ ] **C1** source EOS와 N02 provider의 SHA를 확인하고 기존 accepted Cowling fixture는 동일한 legacy closure로 읽는다.
- [ ] **C2** equilibrium_state와 perturbation_response를 별도 함수로 만들고 closure가 state와 omega에 의존할 수 있도록 결과 타입을 정의한다.
- [ ] **C3** phase를 가로지르는 smooth interpolation을 막고 각 phase에서 미분 일관성을 유지한다. sharp jump 자체를 큰 유한 derivative로 흉내 내지 않는다.
- [ ] **C4** analytic derivative·table endpoint·one-sided query 테스트를 G03 배경과 G04 섭동의 공통 prerequisite으로 배치한다.
- [ ] **C5** frozen/equilibrated response와 missing derivative 상태를 구현한다. finite-rate kernel을 임의 relaxation time으로 채워 넣지 않는다.
- [ ] **C6** 단위 오류, missing chemical derivative, out-of-domain density, duplicate jump side, noncausal state, NaN을 검출하는 테스트를 실행한다.
- [ ] **C7** analytic EOS thermodynamic identity와 barotropic buoyancy-free limit을 검사하고, frozen composition을 켰을 때 응답이 지정식대로 바뀌는지 확인한다.
- [ ] **C8** EOS grid·interpolation order·미분방식 변화로 물질 응답 오차를 측정하고 G16 spectrum error에 전달할 추정량을 저장한다.
- [ ] **C9** 'equilibrium table만으로 모든 g-mode'라는 암묵적 대체가 없는지 함수 호출과 source metadata를 한 번 검토한다.
- [ ] **C10** material fixture, 응답표, 실패 입력과 재현 명령을 보존하고 G03/G04 소비자에게 허용 도메인과 누락 물성을 전달한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_material.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 미시물리 미분이 없는 source는 해당 closure에서 BLOCKED_MODEL_INPUT이다. 같은 EOS의 지원 가능한 평형·barotropic 계산은 별도 상태로 유지한다.

**원전/입력:**

- https://arxiv.org/pdf/1402.5656
- https://arxiv.org/pdf/2003.01259
- https://github.com/cosmosapjw-quantum/NS_Cowling/blob/c78870f9127ef657a88f54751b6887bf5d3a5558/docs/production/RESEARCH_SOLVER_USER_GUIDE.md

## G03. 진공 표면·다중 상경계를 갖는 구대칭 GR 배경

**선행:** G02 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** 기존 finite-cutoff TOV와 구별되는 P(R)=0 진공 접합 배경 및 명시적인 다중 interface 지도를 제공한다.

**이론 산출물:** TOV·중심/표면 asymptotic expansion, Schwarzschild matching, 배경 phase interface의 metric/stress 연속성과 lapse normalization.

**제안 파일 책임:**

- `docs/full_gr/SPHERICAL_BACKGROUND.md`
- `python_frontend/compose_modes/background.py`
- `fortran_modes/src/gr_background_contract.f90`
- `fortran_modes/src/gr_tov_surface.f90`
- `python_frontend/tests/full_gr/test_background_surface.py`

**소비/생산 interface:**

- consumes: `MaterialModel`
- consumes: `ConventionSpec`
- consumes: `기존 native TOV integrator의 재사용 가능한 내부 경로`
- produces: `Background`
- produces: `solve_background(model)`
- produces: `surface_map(background)`
- produces: `interface_states(background)`

**수용 조건:**

- **AC-G03-01 [NOT_RUN]** — analytic constant-density geometry 및 매끄러운 polytrope에서 M,R,metric을 독립 해/적분기와 상대 1e-6 이내로 비교하고 중심 regularity와 TOV residual을 확인한다.
- **AC-G03-02 [NOT_RUN]** — P(R)=0와 e^{2Phi(R)}=1-2GM/(Rc²)의 물리적 진공 접합을 만족한다. 양의 P_cut endpoint는 vacuum_matched=true로 표시되지 않는다.
- **AC-G03-03 [NOT_RUN]** — 0·1·2개 sharp jump, self-bound surface density 및 tiny-core fixture에서 phase 순서와 one-sided states, M/P/metric matching을 보존한다.
- **AC-G03-04 [NOT_RUN]** — 표면 asymptotic order·중심 시작점·integrator/grid 변화의 오차를 분리하고, 저압 EOS 입력이 끝나면 검증되지 않은 외삽 대신 SURFACE_MODEL_INCOMPLETE를 반환한다.

### G03 이론 연구 10단계

- [ ] **R1** 정적 구대칭 isotropic star의 중심 regularity, 내부 phase 경계, 외부 Schwarzschild vacuum 및 observer time을 하나의 background 문제로 정의한다.
- [ ] **R2** 기존 N03/N11의 finite-cutoff 의미와 radial/GR QNM 원전의 진공 표면을 비교하고 기존 배경 데이터의 재사용 범위를 명시한다.
- [ ] **R3** dm/dr=4pi r² epsilon/c², dP/dr=-(epsilon+P)Phi'의 단위·부호와 central density의 종류를 고정한다.
- [ ] **R4** enthalpy integration, radius integration+surface series, 검증된 outer crust completion을 비교하고 EOS 종류별 표면 접근 방법을 선택한다.
- [ ] **R5** 중심 series와 P→0 surface behavior를 유도하고 finite-density self-bound surface와 vanishing-density polytrope를 별도로 처리한다.
- [ ] **R6** shell stress가 없는 interface의 mass/pressure/induced metric 연속성, jump side와 lapse integration constant를 독립 검사한다.
- [ ] **R7** interior Schwarzschild geometry와 두 phase analytic fixture에서 interface 위치와 total mass를 손계산/독립 적분으로 비교한다.
- [ ] **R8** 실제 vacuum-completed model과 명시된 truncated model을 판정한다. 작은 cutoff라는 이유만으로 물리적 진공 matching을 선언하지 않는다.
- [ ] **R9** Background에 r,m,P,epsilon,Phi,Lambda,각 derivative,phase domain,surface type,normalization을 포함하고 섭동 소비자의 continuity 요구를 기록한다.
- [ ] **R10** 배경 모델 identity와 표면/계면 유도·수렴 evidence를 보존하고 G04/G09/G10에서 동일 background를 사용하게 한다.

### G03 코딩 연구 10단계

- [ ] **C1** 기존 solve_tov_contract와 native 배경 interpolation을 조사하고 새 endpoint contract를 별도 함수로 연결한다. old positive-cutoff 결과는 변경하지 않는다.
- [ ] **C2** Background adapter에 spherical metric과 phase별 state/derivative를 노출하고 raw arrays만으로 surface semantics가 사라지지 않게 한다.
- [ ] **C3** phase별 적분·event matching·중심/표면 asymptotic reconstruction을 구현 설계하고 root tolerance와 EOS interpolation tolerance를 분리한다.
- [ ] **C4** analytic geometry, smooth star, one/two-jump, self-bound, missing-crust 사례를 고정하고 초기 실행은 이 소수 fixture에 한정한다.
- [ ] **C5** gr_tov_surface와 surface_map을 완성하여 진공 matched background를 입력부터 artifact까지 생성한다. 외삽 선택은 model hash에 포함한다.
- [ ] **C6** missing low-pressure data, wrong surface flag, swapped phase side, coincident interfaces, zero-radius core 및 invalid central state의 typed failure를 검사한다.
- [ ] **C7** 독립 TOV 적분과 analytic interior solution으로 metric·mass·radius를 확인하고 exterior lapse와 mass matching을 별도 residual로 출력한다.
- [ ] **C8** center radius·grid·surface order·EOS resolution을 각각 바꾸어 M,R와 metric derivative의 오차를 평가하고 G16에 전달한다.
- [ ] **C9** 배경 표면과 perturbation 표면이 서로 다른 radius를 쓰거나 finite cutoff를 숨기는 경로가 없는지 한 번 검토한다.
- [ ] **C10** source/build/config identity, 배경 profile, interface map, residual, 실제 명령과 소요 자원을 보존하고 다음 섭동 노드가 재사용하게 한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_background_surface.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 진공까지의 EOS/outer layer 모델이 정의되지 않으면 해당 GR vacuum claim을 BLOCKED_MODEL_INPUT으로 둔다. 검증된 새 surface prescription 없이 기존 cutoff를 재표지하지 않는다.

**원전/입력:**

- https://arxiv.org/pdf/gr-qc/0011093
- https://adsabs.harvard.edu/pdf/1985ApJ...292...12D
- https://github.com/cosmosapjw-quantum/NS_Cowling/blob/c78870f9127ef657a88f54751b6887bf5d3a5558/docs/production/RESEARCH_SOLVER_USER_GUIDE.md

## G04. 공변 선형화와 GR 방정식 계약

**선행:** G01, G02, G03 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** L

**목표:** δGμν=(8πG/c⁴)δTμν, baryon conservation, thermodynamic closure를 독립 식과 constraint까지 추적 가능한 sector operator로 정식화한다.

**이론 산출물:** (-,+,+,+), exp(-iωt), areal radius, asymptotic time를 고정한 equation ledger와 ell=0/1/>=2 degree-of-freedom 표; geometry/matter residual의 독립 유도.

**제안 파일 책임:**

- `theory/fullgr/linearized_einstein.md`
- `theory/fullgr/conventions.json`
- `fortran_modes/src/gr_operator_contract.f90`
- `python_frontend/tests/full_gr/test_equation_contract.py`

**소비/생산 interface:**

- exports: `EquationContract(background,closure,sector,conventions)`
- exports: `constraint_residual(state,omega,r)`
- exports: `matter_perturbation_map(displacement,metric,closure)`

**수용 조건:**

- **AC-G04-01 [NOT_RUN]** — 선형 Einstein–matter 식과 선택한 reduced system의 차이를 TOV background 및 reduced ODE/constraint를 사용해 on-shell로 소거하면 symbolic residual이 0이며, 생략한 식의 linearized Bianchi dependency가 명시된다. 임의 ansatz 자체의 residual=0을 요구하지 않는다.
- **AC-G04-02 [NOT_RUN]** — ω[rad/s], ε[J/m³], p[Pa], m[kg]에서 모든 방정식 차원이 맞으며 geometrized/SI 왕복 변환 fixture를 통과한다.
- **AC-G04-03 [NOT_RUN]** — ell=0, ell=1, ell>=2의 중심 regular 자유도와 boundary constraint 수가 각각 계산되어 과소·과잉 결정이 없다.
- **AC-G04-04 [NOT_RUN]** — full-GR weak-field limit와 명시적 frozen-metric Cowling reduction을 서로 다른 검증으로 확인하고 잘못된 부호·2π·connection variation 주입을 검출한다.

### G04 이론 연구 10단계

- [ ] **R1** 연구 대상은 비회전 구대칭 평형의 1차 Einstein–matter 섭동으로 고정하고, 진폭차수·시간·단위·gauge를 입력 계약에 적는다.
- [ ] **R2** Thorne–Campolattaro, Detweiler–Lindblom과 각 exceptional-sector 원전을 equation 번호·PDF version으로 고정한다.
- [ ] **R3** 독립 dynamical equation, algebraic constraint, gauge freedom, closure를 별도 claim으로 나누고 가정 없는 all-mode 주장을 금지한다.
- [ ] **R4** RW gauge ODE와 gauge-invariant formulation을 비교하여 생산 변수는 nonsingular RW chart, 독립 residual은 공변식으로 선택한다.
- [ ] **R5** δΓ, δRμν, δGμν와 δ(∇μTμν)를 직접 전개하며 ∇μδTμν만 사용해서 빠지는 connection 항을 기록한다.
- [ ] **R6** 다른 변수/기호체계로 주요 constraint와 중심 regular degree를 다시 계산하여 source equation map과 대조한다.
- [ ] **R7** M/R→0, vacuum, hydrostatic background residual이 0인 fixture에서 각 항의 차원·부호와 물질-계량 결합을 판별한다.
- [ ] **R8** 차이가 발견되면 convention 변환 오류, 원전 typo, closure 불일치를 구분하고 해결되지 않은 식을 downstream executable contract에서 제외한다.
- [ ] **R9** 각 확정 식을 required field, dimensional type, singular domain, Jacobian 의무와 함께 Fortran/Python interface로 옮긴다.
- [ ] **R10** 유도 파일·source hash·확인된 lemma와 미해결 항을 저장하고 한 번의 독립 검토 후 식 변경의 영향 범위만 재검증하도록 인계한다.

### G04 코딩 연구 10단계

- [ ] **C1** 현재 Cowling branch의 geometry·EOS 인터페이스와 고정 units를 읽기 전 복제하지 않고 exact baseline SHA를 기록한다.
- [ ] **C2** 기존 TOV/EOS 재사용 영역과 새 GR perturbation 모듈을 분리하여 source-to-equation mapping을 만든다.
- [ ] **C3** Fortran production evaluator와 별도 symbolic/reference evaluator를 선택하되 generated expression과 원본 derivation identity를 함께 보존한다.
- [ ] **C4** G01–G03 입력 identity를 확인하고 식 단위 검산 job·memory·symbolic timeout을 유한 목록으로 고정한다.
- [ ] **C5** 방정식 계약, dimensional conversion, constraint evaluator와 symbol export를 구현한다; 아직 없는 sector는 explicit unsupported를 반환한다.
- [ ] **C6** unit round trip, sign/time convention, missing derivative, wrong signature 주입 fixture가 오류를 검출하는지 실행한다.
- [ ] **C7** vacuum Einstein residual과 정적 TOV에 대한 선형 constraint identity를 독립 계산 경로와 비교한다.
- [ ] **C8** floating evaluation은 정밀도·radial scale을 바꾸어 cancellation을 측정하고 symbolic identity 검증과 수치 residual floor를 구분한다.
- [ ] **C9** fresh reviewer 한 명에게 source equation과 raw residual을 주고 degree counting·gauge·unit 누락만 검토하게 한다.
- [ ] **C10** 검증 로그와 잔여 의무를 equation ledger에 연결하고 G05–G10에 같은 version의 계약을 인계한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_equation_contract.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 독립 equation count가 맞지 않거나 공변 constraint residual이 설명되지 않으면 해당 sector를 BLOCKED_THEORY로 종료하고 새 노드를 자동 생성하지 않는다.

**원전/입력:**

- https://adsabs.harvard.edu/pdf/1985ApJ...292...12D
- https://adsabs.harvard.edu/pdf/1970ApJ...159..847C
- https://arxiv.org/pdf/gr-qc/0011093
- https://doi.org/10.1098/rspa.1991.0016

## G05. Radial ell=0 안정성·전 overtone BVP

**선행:** G04 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** radial fundamental 및 유한 요청 overtone 범위를 ω² eigenproblem으로 풀고 안정·불안정·zero mode를 보존한다.

**이론 산출물:** ζ=r²e^-Φ ξ, (Pζ′)′+(Q+ω²W)ζ=0; P=Γ1p e^(Λ+3Φ)/r², W=(ε+p)e^(3Λ+Φ)/(c²r²), Q 및 경계 form의 단위 복원.

**제안 파일 책임:**

- `theory/fullgr/radial.md`
- `fortran_modes/src/gr_radial_sl.f90`
- `python_frontend/compose_modes/radial.py`
- `python_frontend/tests/full_gr/test_radial.py`

**소비/생산 interface:**

- exports: `RadialProblem(background,closure,interfaces)`
- exports: `solve_radial(omega2_interval,n_max,tolerances)`
- exports: `RadialMode(omega2,node_count,stability,residuals)`

**수용 조건:**

- **AC-G05-01 [NOT_RUN]** — smooth analytic polytrope에서 shooting과 독립 self-adjoint discretization이 합의한 signed ω²와 n-node ordering을 반환한다.
- **AC-G05-02 [NOT_RUN]** — Kokkotas–Ruoff Table A.18–20 중 입력 정의가 복원된 fixture의 M,R 및 radial frequencies가 표 rounding과 사전 고정 tolerance 이내에 든다.
- **AC-G05-03 [NOT_RUN]** — 동일 equilibrium Γ1인 smooth sequence에서 fundamental ω²의 zero crossing이 mass turning point와 수렴 오차 내에서 일치하고 negative ω²를 누락하지 않는다.
- **AC-G05-04 [NOT_RUN]** — center radius·surface treatment·mesh/precision 변화에 따른 ω² uncertainty가 기록되며 계면·frozen composition에서는 turning-point 동치 주장을 자동 적용하지 않는다.

### G05 이론 연구 10단계

- [ ] **R1** ell=0의 spherically symmetric first-order perturbation과 보존량을 고정하고 GW damping이 없는 adiabatic 범위를 선언한다.
- [ ] **R2** Chandrasekhar와 Kokkotas–Ruoff의 radial master equation·boundary form·표의 polytrope 정의를 잠근다. B03 입력의 density convention, 모형 상수, 단위와 table rounding을 이 노드에서 전사·고정하고 G14가 재사용하도록 source identity를 보존한다.
- [ ] **R3** self-adjointness, real ω², node theorem은 smooth/지정 계면 domain별로 어떤 전제를 필요로 하는지 명시한다.
- [ ] **R4** displacement first-order shooting과 ζ Sturm–Liouville discretization을 비교하여 서로 다른 수치 경로로 채택한다.
- [ ] **R5** P,Q,W를 G,c가 남는 단위로 유도하고 center ζ~r³, surface Δp=0와 boundary bilinear form을 계산한다.
- [ ] **R6** Rayleigh quotient 및 독립 first-order system에서 같은 ω²를 도출하여 Q 부호와 weight positivity를 확인한다.
- [ ] **R7** stable·near-neutral·unstable polytropic 모델을 선택하여 ω² 부호·overtone node 수가 물리를 판별하는지 검산한다.
- [ ] **R8** turning-point mismatch는 equilibrium closure와 interface rate를 먼저 확인하고 해당 정리가 부적용이면 구현 실패로 분류하지 않는다.
- [ ] **R9** signed omega2, growth_rate, node_count, background/closure identity를 output schema로 고정한다.
- [ ] **R10** radial theorem의 domain과 instability test evidence를 G12·G14로 전달하고 임의 EOS 안정성 일반화를 남기지 않는다.

### G05 코딩 연구 10단계

- [ ] **C1** 기존 TOV geometry의 center·surface cutoff와 Γeq 계산을 읽고 radial-only 새 경로의 baseline을 기록한다.
- [ ] **C2** EOS derivative, gravity, boundary series와 eigenvalue accounting 함수의 의존성을 매핑한다.
- [ ] **C3** signed ω² bracketing과 self-adjoint matrix oracle을 선택하고 ω 대신 ω²를 일차 search variable로 둔다.
- [ ] **C4** R2에서 복원한 B03 원전 표와 density·EOS 상수를 실행 fixture로 고정하고 stable/neutral/unstable 모델 및 n_max를 정한다. G05의 비교 입력을 후행 G14에 의존시키지 않는다. 계면 확장은 G09 산출물 없이는 실행하지 않는다.
- [ ] **C5** regular center initialization, surface residual, signed eigenvalue solver와 instability result를 구현한다.
- [ ] **C6** negative eigenvalue 필터·wrong pressure boundary·wrong Γ1를 주입하여 분류가 실패를 검출하는지 확인한다.
- [ ] **C7** SL oracle, polytrope table, Newtonian radial limit를 각기 독립한 physics check로 수행한다.
- [ ] **C8** N,2N,4N과 center radius·surface extrapolation·precision의 단독 refinement로 오차 원천을 분리한다.
- [ ] **C9** fresh review는 near-zero eigenvalue를 양의 root로 둔갑시키는 경계와 Sturm count 적용 범위를 확인한다.
- [ ] **C10** 상태·signed eigenvalues·convergence·비교 입력을 저장하여 다른 mode sector에 radial sorting을 강요하지 않고 인계한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_radial.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** ω²=0 근방의 부호가 오차보다 작으면 NEUTRAL_UNRESOLVED를 반환한다. 원전 EOS 또는 closure가 복원되지 않으면 그 비교 fixture만 BLOCKED_INPUT으로 남긴다.

**원전/입력:**

- https://arxiv.org/pdf/gr-qc/0011093
- https://arxiv.org/pdf/2003.01259

## G06. Exceptional ell=1과 zero-frequency sector

**선행:** G04 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** dipole physical fluid pulsations와 center-of-mass gauge/rotation zero modes를 구분하는 전용 문제를 구성한다.

**이론 산출물:** ell=1 tensor-harmonic degeneracy, COM gauge, polar fluid degrees of freedom, axial stationary-current constraints와 no dipole GW를 유도한다.

**제안 파일 책임:**

- `theory/fullgr/dipole_zero_modes.md`
- `fortran_modes/src/gr_dipole.f90`
- `fortran_modes/src/gr_zero_frequency.f90`
- `python_frontend/tests/full_gr/test_dipole.py`

**소비/생산 interface:**

- exports: `DipoleProblem(background,closure,center_of_mass_gauge)`
- exports: `project_gauge_subspace(state)`
- exports: `ZeroFrequencySector(kind,constraints,physical_degeneracy)`

**수용 조건:**

- **AC-G06-01 [NOT_RUN]** — pure translation fixture는 gauge sector로 분리되지만 COM-fixed internal polar dipole eigenfunctions는 물리적 상태로 유지된다.
- **AC-G06-02 [NOT_RUN]** — ell=1 fluid center regularity가 유도된 finite central motion과 일치하고 ell>=2 center power law를 잘못 적용하는 fixture를 검출한다.
- **AC-G06-03 [NOT_RUN]** — isolated nondissipative dipole exterior의 radiative flux와 GW damping이 0이며 stationary axial rotation과 oscillatory polar sector가 구분된다.
- **AC-G06-04 [NOT_RUN]** — barotropic/nonbarotropic zero-frequency degeneracy가 closure identity에 의존하며 unresolved null-space rank를 finite-frequency mode 발견으로 보고하지 않는다.

### G06 이론 연구 10단계

- [ ] **R1** ell=1을 단순 gauge로 삭제하지 않는 목표와 허용되는 내부 pulsation·stationary rotation 범위를 고정한다.
- [ ] **R2** Campolattaro–Thorne 1970 Sec.II–III와 zero-frequency/inertial-mode 원전의 가정을 기록한다.
- [ ] **R3** COM translation, physical polar dipole, axial angular-momentum perturbation을 서로 다른 equivalence class로 정의한다.
- [ ] **R4** ell>=2 식의 l→1 극한과 직접 dipole harmonic reduction을 비교하고 후자를 기본 유도로 선택한다.
- [ ] **R5** vanishing tensor harmonics를 이용해 field constraints를 줄이고 central displacement의 regularity 및 COM condition을 유도한다.
- [ ] **R6** 외부 metric의 pure-gauge/charge 변화와 radiative freedom 부재를 독립 gauge 또는 invariant 변수로 확인한다.
- [ ] **R7** translation과 internal dipole initial data를 구성하여 projection이 둘을 구별하고 physical solution을 지우지 않는지 계산한다.
- [ ] **R8** null vector가 발견되면 gauge, conserved charge, stationary fluid current, numerical rank loss를 구분한다.
- [ ] **R9** zero-frequency sector와 positive-frequency eigenvalue API를 분리하고 physical degeneracy metadata를 전달한다.
- [ ] **R10** 회전 extension의 Ω→0 기준 상태를 저장하되 spherical zero mode를 곧바로 r-mode frequency로 명명하지 않는다.

### G06 코딩 연구 10단계

- [ ] **C1** 기존 l=2 하드코딩과 center displacement convention을 찾아 새 ell=1 route가 재사용하면 안 되는 부분을 표시한다.
- [ ] **C2** harmonic coefficients, gauge projection, COM integral 및 exterior constraints의 의존성을 기록한다.
- [ ] **C3** direct dipole equations와 rank-revealing null-space analysis를 선택하며 omega division을 제거한다.
- [ ] **C4** 두 gauge fixture와 두 closure fixture를 고정하고 rank tolerance·precision ladder를 유한하게 둔다.
- [ ] **C5** dipole operator, COM gauge constraint, zero-mode registry와 explicit nonradiative result를 구현한다.
- [ ] **C6** l>=2 formula injection, translation-as-mode counting, physical dipole deletion을 negative tests로 검출한다.
- [ ] **C7** 원전의 no dipole GW, finite central displacement, stationary differential rotation을 discrete residual로 확인한다.
- [ ] **C8** mesh·gauge parameter·SVD tolerance·precision 변화에 null-space rank와 physical frequency가 안정적인지 확인한다.
- [ ] **C9** fresh reviewer에게 physical/gauge basis를 이름 없이 제공하여 equations와 conserved quantities로 분류하게 한다.
- [ ] **C10** 분류 근거와 null-space basis를 export하여 G12의 저주파 처리와 회전 node의 degeneracy lifting에 인계한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_dipole.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** gauge와 physical null space를 분리할 근거가 없으면 UNRESOLVED_NULLSPACE로 멈추며 ell=1 전체를 unsupported 또는 pure gauge로 축소하지 않는다.

**원전/입력:**

- https://adsabs.harvard.edu/pdf/1970ApJ...159..847C
- https://doi.org/10.1103/PhysRevD.63.024019

## G07. Polar full-GR fluid–spacetime operator

**선행:** G04 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** ell>=2의 f,p,g,interface 및 polar spacetime mode가 같은 Einstein–fluid operator에서 나올 수 있도록 구성한다.

**이론 산출물:** DL85의 H1,K,W,X 네 first-order 식, H0,V reconstruction, 두 independent center regular basis와 Δp surface constraint; frozen composition closure를 명시한다.

**제안 파일 책임:**

- `theory/fullgr/polar_ld.md`
- `fortran_modes/src/gr_polar_ld.f90`
- `fortran_modes/src/gr_polar_center.f90`
- `python_frontend/tests/full_gr/test_polar_operator.py`

**소비/생산 interface:**

- exports: `PolarOperator(background,closure,ell)`
- exports: `regular_basis(omega,r_center)`
- exports: `surface_state_to_master(state,omega)`

**수용 조건:**

- **AC-G07-01 [NOT_RUN]** — DL85 nonsingular formulation이 symbolic/source residual과 일치하고 1983 eliminated-variable denominator가 0이 되는 고주파 fixture에서도 해당 가짜 특이점이 발생하지 않는다.
- **AC-G07-02 [NOT_RUN]** — center regular basis 두 개가 독립이며 radius/normalization을 바꿔도 동일 surface solution subspace를 만든다.
- **AC-G07-03 [NOT_RUN]** — closed interior BVP의 residual 및 algebraic constraints가 mesh/precision refinement에 따라 수렴하고 f/p/g/spacetime states에 서로 다른 chart 필요성이 기록된다.
- **AC-G07-04 [NOT_RUN]** — δg=0으로 정의한 별도 Cowling reduction과 weak-field Einstein–Poisson limit를 구분하여 각각 올바른 operator 항을 회복한다.

### G07 이론 연구 10단계

- [ ] **R1** ell>=2 polar, static perfect fluid, closure Γ1 및 metric time normalization을 입력으로 고정한다.
- [ ] **R2** DL85 Eq.(5)–(11) 및 center expansion을 원PDF로 잠그고 1983 식의 내부 특이점 교정을 기록한다.
- [ ] **R3** 네 독립 radial equations와 algebraic reconstruction의 유효 주파수 영역을 claim별로 적는다.
- [ ] **R4** LD85, LMI/AAKS 계열을 비교하여 생산 고주파 경로는 LD85, 독립 residual 또는 time-domain은 다른 계열로 선택한다.
- [ ] **R5** metric ansatz와 displacement를 Einstein–Euler에 대입하여 H1,K,W,X 식과 center series를 재유도한다.
- [ ] **R6** H0 elimination denominator와 determinant를 확인하고 independent variable change에서 같은 physical solution space를 얻는다.
- [ ] **R7** ω와 central density를 바꿔 p-mode 인공특이점과 저주파 V cancellation을 구분하는 계산을 설계한다.
- [ ] **R8** 고주파 nonsingularity를 omega=0까지의 안정성으로 확대하지 않고 저주파 obligation을 G12에 명시한다.
- [ ] **R9** background derivative, thermodynamic closure, center basis, physical residual 및 master-function mapping interface를 확정한다.
- [ ] **R10** equation version, normalization, unresolved low-frequency regime를 저장하고 outgoing boundary는 G10 계약에 위임한다.

### G07 코딩 연구 10단계

- [ ] **C1** 기존 Cowling W,V 및 Δp convention을 읽고 GR variables와의 mapping을 작성한다.
- [ ] **C2** EOS/TOV interpolation을 유지하되 perturbation matrix 및 center initializer를 새 모듈로 분리한다.
- [ ] **C3** complex arithmetic, scaled variables, basis propagation과 algebraic-constraint evaluation 방법을 결정한다.
- [ ] **C4** 고정 ell 목록과 고/중/저 frequency fixtures를 정하고 root finder 없이 operator 검증부터 수행한다.
- [ ] **C5** LD85 matrix, regular basis, algebraic reconstruction과 source equation identifiers를 구현한다.
- [ ] **C6** derivative finite differences, wrong H0 sign, dimension mismatch, fake denominator pole를 검출하는 software tests를 실행한다.
- [ ] **C7** 공변 Einstein residual, center regularity, vacuum matching-ready state를 독립 경로와 비교한다.
- [ ] **C8** center series order·r0·ODE step·precision에 따른 propagated subspace 오차를 측정한다.
- [ ] **C9** fresh review는 fluid/spacetime coupling과 source equation fidelity를 확인하며 root convergence만으로 식을 승인하지 않는다.
- [ ] **C10** operator evidence를 G11 spectral engine에 인계하고 물리 mode label은 G13 전까지 provisional로 유지한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_polar_operator.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** constraint가 수렴하지 않거나 algebraic elimination이 정의역 안에서 미분류 pole을 만들면 BLOCKED_EQUATIONS로 종료한다. low-frequency failure는 G12에 기록한다.

**원전/입력:**

- https://adsabs.harvard.edu/pdf/1985ApJ...292...12D
- https://arxiv.org/pdf/1402.5656
- https://arxiv.org/abs/gr-qc/9704023

## G08. Axial GR spacetime 및 stationary-fluid sector

**선행:** G04 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** ell>=2 axial master equation으로 ordinary/trapped w candidates를 계산할 기반을 만들고 zero-frequency fluid currents를 별도 보존한다.

**이론 산출물:** dr*/dr=e^(Λ-Φ), V-=e^(2Φ)[ell(ell+1)/r²-6Gm/(c²r³)+4πG(ε-p)/c⁴], Z~r^(ell+1); nonzero-frequency와 stationary source 분리.

**제안 파일 책임:**

- `theory/fullgr/axial.md`
- `fortran_modes/src/gr_axial_master.f90`
- `fortran_modes/src/gr_tortoise_map.f90`
- `python_frontend/tests/full_gr/test_axial_operator.py`

**소비/생산 interface:**

- exports: `AxialOperator(background,ell)`
- exports: `axial_potential(r)`
- exports: `axial_regular_basis(omega,r0)`
- exports: `stationary_axial_current(profile)`

**수용 조건:**

- **AC-G08-01 [NOT_RUN]** — interior potential의 차원이 m^-2이고 ε=p=0에서 Schwarzschild Regge–Wheeler potential과 일치한다.
- **AC-G08-02 [NOT_RUN]** — regular center solution과 interface/surface derivative 조건이 독립 metric perturbation reconstruction의 Einstein residual을 만족한다.
- **AC-G08-03 [NOT_RUN]** — ordinary compact-star fixture와 ultracompact diagnostic fixture를 구분하여 모든 axial w에 R<3GM/c²를 요구하는 잘못된 제한을 검출한다.
- **AC-G08-04 [NOT_RUN]** — ω=0 stationary current는 gauge 또는 radiative w로 자동 분류되지 않고 angular-momentum/closure 정보와 함께 반환된다.

### G08 이론 연구 10단계

- [ ] **R1** static spherical perfect fluid의 axial nonzero-frequency homogeneous sector와 stationary current sector를 별개로 정의한다.
- [ ] **R2** Chandrasekhar–Ferrari stellar scattering equation과 Kokkotas1994 axial spectrum 원전을 고정한다.
- [ ] **R3** ordinary w, wII, 조건부 trapped w와 fluid zero subspace를 별도 claim으로 두고 존재 조건을 구분한다.
- [ ] **R4** master equation과 first-order metric equations를 비교하여 생산은 master, 검증은 reconstruction residual로 선택한다.
- [ ] **R5** axial harmonic reduction과 tortoise map을 유도하고 ε-p 항·6m 항·c,G 차원을 확인한다.
- [ ] **R6** vacuum 및 center Frobenius 해를 독립적으로 계산하여 ell dependence와 normalization을 대조한다.
- [ ] **R7** compactness를 변화시켜 potential well의 형성과 ordinary barrier scattering을 구분하는 diagnostic을 구성한다.
- [ ] **R8** trapped branch가 없다는 결과를 모든 axial modes 부재로 확대하지 않고 해당 spectral window만 판정한다.
- [ ] **R9** potential, center data, stationary source, reconstruction과 boundary flux interface를 제공한다.
- [ ] **R10** 계량 reconstruction과 zero-frequency scope를 G11/G12/G15에 전달한다.

### G08 코딩 연구 10단계

- [ ] **C1** TOV의 epsilon/p/m/Phi convention과 existing axial 관련 코드의 존재를 먼저 확인한다.
- [ ] **C2** geometry sampling·tortoise mapping·master evaluator·metric reconstruction의 의존성을 분리한다.
- [ ] **C3** complex second-order ODE와 log derivative chart를 선택하고 chart pole을 physical pole과 구별하는 metadata를 설계한다.
- [ ] **C4** vacuum·regular-star·ultracompact diagnostic fixtures와 ell 목록을 고정한다.
- [ ] **C5** axial potential, regular basis, first-order propagation 및 stationary source registry를 구현한다.
- [ ] **C6** epsilon/p swap, 2GM/Rc² factor, wrong tortoise derivative 및 ell restriction 오류를 주입하여 검출한다.
- [ ] **C7** vacuum RW equation과 reconstructed Einstein residual, source-free flux relation을 비교한다.
- [ ] **C8** radial mesh·potential interpolation·r0·precision을 바꿔 phase 및 subspace 오차를 분리한다.
- [ ] **C9** fresh review는 ordinary axial spectrum과 trapped-only 오해, ω=0 division 처리에 집중한다.
- [ ] **C10** potential and basis receipts를 G10/G11/G15에 인계하고 아직 구하지 않은 complex roots를 mode 지원 PASS로 표시하지 않는다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_axial_operator.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** potential/reconstruction residual이 설명되지 않으면 BLOCKED_THEORY_OR_IMPLEMENTATION으로 종료한다. diagnostic acausal uniform-density 모델은 astrophysical validity claim에서 제외한다.

**원전/입력:**

- https://doi.org/10.1098/rspa.1991.0016
- https://doi.org/10.1093/mnras/268.4.1015
- https://doi.org/10.1103/PhysRevD.63.024019

## G09. 물질 계면·다중 density jump의 GR matching

**선행:** G03, G04 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** sharp surface와 유한 개 내부 계면의 displacement/traction/metric matching을 no-shell 조건과 지정 전환법칙에 맞게 구성한다.

**이론 산출물:** linearized induced metric/extrinsic curvature continuity; slow [xi^r]=[Δp]=0, rapid [Δp]=[xi^r-Δp/p0′]=0; interface 위치와 one-sided derivative 정의.

**제안 파일 책임:**

- `theory/fullgr/interfaces.md`
- `fortran_modes/src/gr_junctions.f90`
- `python_frontend/compose_modes/interfaces.py`
- `python_frontend/tests/full_gr/test_gr_junctions.py`

**소비/생산 interface:**

- exports: `InterfaceLaw(kind,radius,one_sided_states,parameters)`
- exports: `junction_matrix(omega,background,law)`
- exports: `junction_residual(left,right,interface_displacement)`

**수용 조건:**

- **AC-G09-01 [NOT_RUN]** — slow/rapid ideal limits의 fluid matching이 Tonetto–Lugones Eq.(32)–(41)과 같은 convention으로 일치하고 metric junction residual도 독립적으로 확인된다.
- **AC-G09-02 [NOT_RUN]** — density jump→0에서 smooth-star 결과를 회복하고 여러 interface 순서·one-sided interpolation이 물리적 radial ordering과 일치한다.
- **AC-G09-03 [NOT_RUN]** — finite positive-pressure cutoff를 vacuum으로 붙이는 입력과 shell stress를 생략한 불일치 모델을 명시적으로 거절한다.
- **AC-G09-04 [NOT_RUN]** — interface stiffness·jump height·conversion law 변화에 따른 residual과 mode movement가 보존되며 미정 kinetic law에 임의 rapid/slow 보간을 사용하지 않는다.

### G09 이론 연구 10단계

- [ ] **R1** 표면장력·surface stress 없는 ideal sharp interface를 기본으로 고정하고 shell/finite-rate 경우 별도 입력 의무를 명시한다.
- [ ] **R2** Tonetto–Lugones의 nonradial junction derivation과 적용 pressure/displacement convention을 잠근다.
- [ ] **R3** background continuity, perturbed geometry continuity, fluid conversion condition을 분리하여 필요한 독립 조건 수를 센다.
- [ ] **R4** transfer matrix와 global multiple shooting matching을 비교해 여러 jump에서는 global block matching을 기본으로 선택한다.
- [ ] **R5** 이동하는 계면의 pressure와 areal displacement를 계산하여 slow/rapid 두 ideal limit와 metric 조건을 유도한다.
- [ ] **R6** covariant junction form과 coordinate one-sided formula가 같은 constraint를 주는지 독립 확인한다.
- [ ] **R7** zero jump, closely spaced two jumps, self-bound finite-density surface를 판별하는 synthetic models를 정의한다.
- [ ] **R8** new interface mode의 출현은 closure별로 해석하며 numerical stiffness와 physical conversion effect를 구분한다.
- [ ] **R9** 각 interface에 law ID, left/right thermodynamics, p0′, location uncertainty와 junction matrix를 요구한다.
- [ ] **R10** full-GR junction ledger를 G12/G14/G15에 전달하고 Cowling transfer matrix를 증거 없이 그대로 승격하지 않는다.

### G09 코딩 연구 10단계

- [ ] **C1** 현재 Maxwell source representation과 one-sided EOS query 계약을 읽고 GR에서 필요한 metric fields를 추가로 매핑한다.
- [ ] **C2** interface event location, layer propagation, material law와 metric matching 의존성을 나눈다.
- [ ] **C3** block multiple shooting과 explicit interface displacement 변수를 채택하여 큰 transfer-product conditioning을 피한다.
- [ ] **C4** 단일·두 개·유한 다중 jump fixture와 refinement 순서를 고정하고 과도한 자동 case 증식을 금지한다.
- [ ] **C5** law registry, junction matrices, one-sided state queries와 residual outputs를 구현한다.
- [ ] **C6** left/right flip, missing pressure continuity, duplicated interface, wrong p′ 사용을 검출하는 tests를 실행한다.
- [ ] **C7** smooth limit, no-shell GR matching, ideal slow/rapid 원전 조건을 독립 경로로 확인한다.
- [ ] **C8** interface location·EOS derivative·layer resolution 변화로 frequency와 residual uncertainty를 추정한다.
- [ ] **C9** fresh reviewer는 condition count, gauge-consistent interface displacement, shell assumption을 검토한다.
- [ ] **C10** accepted law의 범위와 blocked kinetic inputs를 명시하여 다음 spectral/extension node로 인계한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_gr_junctions.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 계면 kinetic/surface stress 입력이 없으면 해당 law는 BLOCKED_INPUT이다. ideal slow/rapid 검증 결과를 finite-rate model의 성공으로 바꾸지 않는다.

**원전/입력:**

- https://arxiv.org/pdf/2003.01259
- https://arxiv.org/pdf/1402.5656

## G10. Vacuum exterior와 outgoing Dirichlet-to-Neumann map

**선행:** G03, G04 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** 실제 표면에서 무한원 outgoing GR 경계를 연결하는 안정적 complex-frequency exterior evaluator를 만든다.

**이론 산출물:** Schwarzschild RW/Zerilli exterior, exp(-iωt)에서 Zout~exp(+iωr*/c), analytic continuation sheet, meromorphic DtN의 chart poles와 matching invariance.

**제안 파일 책임:**

- `theory/fullgr/outgoing_boundary.md`
- `fortran_modes/src/gr_exterior_complex_contour.f90`
- `fortran_modes/src/gr_exterior_continued_fraction.f90`
- `python_frontend/tests/full_gr/test_outgoing.py`

**소비/생산 interface:**

- exports: `ExteriorProblem(mass,ell,parity,time_convention)`
- exports: `outgoing_subspace(omega,r_match,method)`
- exports: `exterior_dtn(omega,r_match)`
- exports: `exterior_residual_and_poles()`

**수용 조건:**

- **AC-G10-01 [NOT_RUN]** — outgoing/incoming sign fixture가 time convention과 일치하고 damping QNM의 실수-r 공간 발산을 수치법에서 제어한다.
- **AC-G10-02 [NOT_RUN]** — complex-contour와 continued-fraction 또는 독립 exterior collocation이 고정 주파수 집합의 outgoing subspace/DtN를 수용오차 내로 일치시킨다.
- **AC-G10-03 [NOT_RUN]** — matching radius·contour angle·asymptotic order·precision refinement가 고정 frequency probes에서 동일 outgoing solution subspace/DtN를 오차 내 재현하며 로그 branch와 known poles가 기록된다. 실제 stellar-root의 exterior refinement 안정성은 G11/G16에서 검사한다.
- **AC-G10-04 [NOT_RUN]** — finite-radius plane-wave fitting만 사용한 결과는 exact outgoing claim으로 표시되지 않고 ell<=1과 positive-pressure truncation의 잘못된 exterior 연결을 거절한다.

### G10 이론 연구 10단계

- [ ] **R1** static Schwarzschild exterior, true vacuum surface, ell>=2와 시간 convention을 입력 계약에 고정한다.
- [ ] **R2** Zerilli/RW 및 Andersson–Kokkotas–Schutz complex-coordinate, Leins–Nollert–Soffel continued-fraction 원전을 확인한다.
- [ ] **R3** outgoing analytic solution, DtN ratio, normalization pole, physical QNM pole를 다른 수학적 객체로 구분한다.
- [ ] **R4** complex contour와 continued fraction을 비교해 전자는 생산 후보, 후자는 독립 검산으로 두고 finite-radius fit의 근사 범위를 적는다.
- [ ] **R5** r*=r+2GM/c² log(r/(2GM/c²)-1), outgoing asymptotic series와 radial complex contour를 지정한 branch에서 유도한다.
- [ ] **R6** Wronskian·flux identity와 다른 exterior method에서 동일 outgoing subspace를 얻는지 확인한다.
- [ ] **R7** 약감쇠·강감쇠·negative imaginary axis 근방의 고정 frequency probes로 contamination과 branch sensitivity를 판별한다.
- [ ] **R8** DtN pole를 발견하면 ratio chart singularity인지 진짜 eigenproblem pole인지 판정하고 미분류 상태를 유지한다.
- [ ] **R9** frequency sheet, contour, endpoint, asymptotic order, pole registry 및 error estimate를 API에 필수화한다.
- [ ] **R10** outgoing normalization·phase와 검증 domain을 G11에 전달하여 root-count analyticity contract의 입력으로 삼는다.

### G10 코딩 연구 10단계

- [ ] **C1** 기존 surface cutoff와 lapse normalization이 vacuum match에 충분한지 확인하고 미충족 입력은 분리한다.
- [ ] **C2** polar/axial master transforms, exterior potential, contour mapping, ratio charts 의존성을 작성한다.
- [ ] **C3** scaled outgoing solution 또는 log derivative를 사용하되 zero crossing chart switches를 추적한다.
- [ ] **C4** 고정 real/complex frequency probe 집합과 두 method resource budgets를 정한다.
- [ ] **C5** complex-contour evaluator와 독립 continued-fraction evaluator, incoming contamination diagnostic을 구현한다.
- [ ] **C6** wrong outgoing sign, log branch jump, missing c, mislabeled DtN pole를 negative fixtures로 검출한다.
- [ ] **C7** vacuum wave equation, Wronskian constancy 및 independent outgoing subspace 일치를 측정한다.
- [ ] **C8** r_match·outer contour endpoint·angle·series order·precision을 각각 바꾸어 exterior error를 분리한다.
- [ ] **C9** fresh reviewer는 원전의 exp(+iωt) convention 변환과 chart pole 처리를 확인한다.
- [ ] **C10** 검증된 exterior domain과 불안정 frequency probes를 저장하고 모든 complex plane에서 성공했다고 확대하지 않는다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_outgoing.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 두 exterior method가 정밀도·endpoint refinement 후에도 합의하지 않으면 UNRESOLVED_OUTGOING으로 반환한다. root 탐색 tolerance를 느슨하게 해 exterior 실패를 숨기지 않는다.

**원전/입력:**

- https://arxiv.org/abs/gr-qc/9503014
- https://doi.org/10.1103/PhysRevD.48.3467
- https://adsabs.harvard.edu/pdf/1985ApJ...292...12D

## G11. 복소 고유치 엔진과 유한영역 root accounting

**선행:** G07, G08, G10 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** 유한 복소주파수 영역에서 roots를 찾고 누락·중복·극·경계근을 구분하는 공통 nonselfadjoint spectral engine을 만든다.

**이론 산출물:** analytic matching matrix M(ω), Evans/Jost determinant D(ω), contour winding NZ-NP, resolvent moments와 algebraic multiplicity; branch/normalization 조건.

**제안 파일 책임:**

- `theory/fullgr/spectral_count.md`
- `fortran_modes/src/gr_matching_determinant.f90`
- `python_frontend/compose_modes/contours.py`
- `python_frontend/compose_modes/spectrum.py`
- `python_frontend/tests/full_gr/test_complex_spectrum.py`

**소비/생산 interface:**

- exports: `SpectralWindow(ell,parity,omega_domain,sheet,exclusions)`
- exports: `matching_matrix(omega)`
- exports: `root_count(contour,pole_registry)`
- exports: `solve_window(budget)`
- exports: `SpectrumReport(roots,counts,unresolved_tiles)`

**수용 조건:**

- **AC-G11-01 [NOT_RUN]** — 정확히 알려진 polynomial/meromorphic matrix fixtures에서 roots, poles, multiplicity 및 boundary-root 상태를 정확히 구분한다.
- **AC-G11-02 [NOT_RUN]** — D의 analyticity/normalization contract와 pole registry를 확인한 contour에서 N,2N,4N quadrature count와 subcontour count가 합의한다.
- **AC-G11-03 [NOT_RUN]** — 한 contour의 recovered multiplicity가 pole-corrected count와 일치해야 COUNT_MATCHED_NUMERICALLY를 부여하고 미해결 tile은 결과에서 누락하지 않는다.
- **AC-G11-04 [NOT_RUN]** — physical candidate마다 independent residual·outgoing contamination·precision/refinement·duplicate relation을 기록하고 SVD minimum 또는 real sign scan만으로 completeness를 선언하지 않는다.

### G11 이론 연구 10단계

- [ ] **R1** 요청 ell/parity, 복소 window, branch sheet, zero-frequency exclusion과 finite budget를 정의한다.
- [ ] **R2** argument principle과 Beyn holomorphic NEP 가정을 확인하고 root locator와 count estimator의 논리적 역할을 구분한다.
- [ ] **R3** roots, determinant poles, basis gauge factors, repeated roots와 branch-cut contributions를 서로 다른 claim으로 둔다.
- [ ] **R4** scalar winding+local polishing, contour resolvent moments, spectral collocation을 비교하여 baseline locator/count와 independent oracle를 선택한다.
- [ ] **R5** matching matrix의 analytic dependence를 유도하고 D′/D integral이 NZ-NP를 센다는 조건을 normalization까지 전개한다.
- [ ] **R6** conjugate/absolute-value 기반 QR·SVD normalization이 analytic derivative를 깨뜨리는지 확인하고 factor tracking 또는 정당한 winding representation을 도출한다.
- [ ] **R7** double root, near-coincident pair, pole-zero cancellation, contour 경계근 fixture로 방법별 failure를 구분한다.
- [ ] **R8** count가 정수에 가까운 것과 rigorous certification을 구분하고 불일치 원인이 미해결이면 해당 tile을 그대로 보존한다.
- [ ] **R9** root residual과 root count API를 분리하고 claimed window·branch·multiplicity·unresolved domain을 output contract에 넣는다.
- [ ] **R10** 선택된 spectral algorithms와 수학적 전제·제외영역을 G12/G13/G14에 전달한다.

### G11 코딩 연구 10단계

- [ ] **C1** 기존 real-frequency bracket finder와 failure/status accounting을 읽고 complex engine이 재사용할 provenance만 선택한다.
- [ ] **C2** interior basis, exterior subspace, matching determinant, contour schedule, local polish의 의존성을 나눈다.
- [ ] **C3** complex analytic determinant와 independent singular-value residual을 구현 전략으로 고정하며 SVD 값을 analytic D로 사용하지 않는다.
- [ ] **C4** 최대 tile 수·quadrature depth·frequency evaluations·precision escalation 횟수를 고정한다.
- [ ] **C5** contour evaluator, known-pole correction, local roots, multiplicity/duplicate accounting과 partial-spectrum report를 구현한다.
- [ ] **C6** exact meromorphic fixtures와 branch boundary·NaN·budget exhaustion·normalization switch cases를 검증한다.
- [ ] **C7** 고정 polar/axial stellar windows에서 residual, count, outgoing condition과 independent method의 root set을 비교한다.
- [ ] **C8** contour resolution·deformation·ODE tolerance·precision 변화에 count와 root error가 안정적인지 측정한다.
- [ ] **C9** fresh reviewer는 missing roots를 NO_PHYSICAL_MODE로 오분류하는 경로와 비정칙 determinant 사용을 검사한다.
- [ ] **C10** every evaluated tile과 root provenance를 저장하고 count가 맞는 검증 window만 주장한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_complex_spectrum.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** count mismatch, branch ambiguity, unresolved poles 또는 budget exhaustion은 INCOMPLETE_WINDOW로 종료한다. 새 tile/node를 무한 자동 생성하지 않는다.

**원전/입력:**

- https://arxiv.org/pdf/1003.1580
- https://arxiv.org/pdf/gr-qc/9507034
- https://arxiv.org/abs/gr-qc/9503014

## G12. 저주파·고 overtone·conditioning 공통 처리

**선행:** G05, G06, G07, G08, G09, G10, G11 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** ω≈0, 약감쇠 g, high-p/w overtone, 다중계면의 조건수 문제를 다루고 계산 가능 범위와 unresolved damping을 정직하게 반환한다.

**이론 산출물:** H1,K,W,V low-frequency chart, exact zero-frequency limits, scaled/high-order basis와 precision/error escalation 기준; resolved Imω의 의미.

**제안 파일 책임:**

- `theory/fullgr/conditioning.md`
- `fortran_modes/src/gr_polar_lowfreq.f90`
- `fortran_modes/src/gr_scaled_propagation.f90`
- `python_frontend/compose_modes/precision_policy.py`
- `python_frontend/tests/full_gr/test_conditioning.py`

**소비/생산 interface:**

- exports: `ConditioningPolicy(frequency_regimes,precision_ladder,phase_resolution)`
- exports: `choose_chart(omega,background)`
- exports: `solve_with_error_budget(problem)`
- exports: `DampingEstimate(value,bound,status)`

**수용 조건:**

- **AC-G12-01 [NOT_RUN]** — LD85 고주파 chart와 H1,K,W,V low-frequency chart가 겹치는 검증 영역에서 같은 eigenpairs/residuals를 반환한다.
- **AC-G12-02 [NOT_RUN]** — barotropic zero-frequency limit와 stratified low-g fixtures에서 cancellation 감소가 independent high-precision 결과로 확인된다.
- **AC-G12-03 [NOT_RUN]** — 유한 n_max/ell_max 고 overtone fixture에서 phase resolution·basis rank·mesh/precision refinement가 사전 목표 error에 도달하거나 정확히 unresolved를 반환한다.
- **AC-G12-04 [NOT_RUN]** — abs(Im omega)<=5*u_Im이면 damping/growth time point estimate를 확정하지 않고 DAMPING_UNRESOLVED 또는 정당한 bound를 출력한다. 물리적으로 무감쇠인 sector는 ABSENT_BY_MODEL과 근거를 별도로 기록한다.

### G12 이론 연구 10단계

- [ ] **R1** low/high-frequency, tiny damping, turning point, close interfaces의 수치 조건을 고정하고 각기 다른 물리 limit를 구분한다.
- [ ] **R2** Krüger–Ho–Andersson Appendix B와 DL85 cancellation 설명, 강감쇠 exterior 원전을 읽는다.
- [ ] **R3** low-frequency regularity, damping resolution, high-overtone count와 family identity를 독립 claim으로 나눈다.
- [ ] **R4** variable chart, multiple shooting, continuous orthogonalization, higher precision을 비교해 문제 원인별 최소 개입을 정한다.
- [ ] **R5** V를 ω²로 나눠 복원하는 식을 제거한 low-frequency system과 ω=0 constraint system을 별도로 유도한다.
- [ ] **R6** overlap domain에서 두 chart의 algebraic transform 및 physical residual이 같은지 독립 계산한다.
- [ ] **R7** ω→0와 n 증가 sequence를 사용해 truncation error, roundoff, basis collapse, true spectral accumulation을 판별한다.
- [ ] **R8** 해결되지 않은 damping을 zero라고 단정하지 않고 interval/bound와 가능 unstable sign을 남긴다.
- [ ] **R9** regime, chart, precision, condition estimate, frequency/damping error와 stop reason을 result schema에 전달한다.
- [ ] **R10** 검증된 frequency/order range와 failure mechanism을 mode identity·benchmark 단계로 인계한다.

### G12 코딩 연구 10단계

- [ ] **C1** 기존 high/low frequency 실패 기록과 current numeric types를 확인하고 재현 fixture를 고정한다.
- [ ] **C2** interior chart, exterior precision, EOS interpolation, interface blocks와 root polishing의 condition 영향을 분리한다.
- [ ] **C3** scaled basis와 multiple shooting을 기본으로 하고 high precision은 명시한 의무가 있을 때만 escalate한다.
- [ ] **C4** 유한 precision ladder와 n/ell/window limits를 고정하여 all-mode 요청의 무한 계산을 막는다.
- [ ] **C5** low-frequency evaluator, chart switching, error-estimate transport와 unresolved damping outputs를 구현한다.
- [ ] **C6** catastrophic cancellation, zero division, rank collapse, tiny Imω sign flip와 exhausted precision fixtures를 검증한다.
- [ ] **C7** low-frequency 원전 경로와 high-precision independent solves에서 같은 physical state를 비교한다.
- [ ] **C8** 한 번에 한 오차 원천을 refinement하여 background·interior·exterior·root·roundoff contribution을 분리한다.
- [ ] **C9** fresh review는 tiny positive damping을 수치잡음에서 발명하거나 실패를 mode absence로 변환하는지 확인한다.
- [ ] **C10** range-specific conditioning certificate와 unresolved cases를 G13/G14 및 release matrix에 저장한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_conditioning.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** precision ladder의 끝에서도 requested error를 충족하지 못하면 NUMERICALLY_UNRESOLVED로 종료한다. 임의 tolerance 완화나 infinite retry로 PASS를 만들지 않는다.

**원전/입력:**

- https://arxiv.org/pdf/1402.5656
- https://adsabs.harvard.edu/pdf/1985ApJ...292...12D
- https://arxiv.org/abs/gr-qc/9503014
- https://arxiv.org/pdf/gr-qc/0011093

## G13. Mode identity·branch continuation·분류 불확실성

**선행:** G11, G12 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** complex eigenpair의 mathematical existence와 f/p/g/interface/w family·overtone label을 구분하며 avoided crossing과 혼합 상태를 추적한다.

**이론 산출물:** normalization/phase invariant eigenfunction comparison, relevant adjoint/subspace overlap, restoring-force localization, parameter continuation과 label ambiguity 규칙.

**제안 파일 책임:**

- `theory/fullgr/mode_identity.md`
- `python_frontend/compose_modes/mode_identity.py`
- `python_frontend/compose_modes/continuation.py`
- `python_frontend/tests/full_gr/test_mode_identity.py`

**소비/생산 interface:**

- exports: `ModeIdentity(sector,family,overtone,confidence,evidence)`
- exports: `compare_subspaces(previous,current,inner_product)`
- exports: `continue_branch(parameter_path,budget)`
- exports: `IdentityReport(assignments,ambiguities)`

**수용 조건:**

- **AC-G13-01 [NOT_RUN]** — complex phase·amplitude normalization 변화가 동일 eigenpair identity를 바꾸지 않으며 frequency sorting만으로 label을 부여하지 않는다.
- **AC-G13-02 [NOT_RUN]** — known avoided-crossing fixture에서 eigenvalue branch continuity와 restoring-character exchange를 별도로 표현한다.
- **AC-G13-03 [NOT_RUN]** — multiple/near-degenerate roots에는 single-vector match 대신 subspace tracking 또는 AMBIGUOUS_IDENTITY를 반환한다.
- **AC-G13-04 [NOT_RUN]** — radial node theorem을 복소 QNM 전체에 일반화하지 않고 f/p/g/interface/w labels마다 사용한 continuity·profile·source evidence를 기록한다.

### G13 이론 연구 10단계

- [ ] **R1** mode existence, eigenvalue branch, physical-character family, overtone convention을 서로 다른 identity 항목으로 정의한다.
- [ ] **R2** 원전별 g0/g1·wI/wII naming을 잠그고 benchmark labels의 convention 차이를 기록한다.
- [ ] **R3** 고유함수 phase invariance와 continuous branch tracking은 주장하되 임의 parameter space의 전역적 유일 labeling은 요구하지 않는다.
- [ ] **R4** nearest frequency, profile overlap, biorthogonal/subspace continuation을 비교해 degeneracy에 맞는 계층을 선택한다.
- [ ] **R5** 적절한 finite-domain 또는 regularized pairing과 normalized displacement/metric profiles의 비교식을 정의한다.
- [ ] **R6** adjoint weighting의 물리적 의미와 outgoing eigenfunction의 공간발산 때문에 naive infinite L2 norm이 실패함을 확인한다.
- [ ] **R7** avoided crossing, exact degeneracy, interface-localized mode 및 fluid–spacetime mixed state를 판별하는 fixture를 구성한다.
- [ ] **R8** label이 불확실해도 eigenpair 자체가 검증되면 해당 사실을 유지하며 unknown family를 failed root로 바꾸지 않는다.
- [ ] **R9** identity evidence, alternative labels, overlap scores, parameter-path provenance를 schema로 전달한다.
- [ ] **R10** confirmed labels와 ambiguities를 benchmark/release에 인계하고 continuation seed가 새 root의 독립 증거가 아님을 적는다.

### G13 코딩 연구 10단계

- [ ] **C1** 기존 Cowling branch admission/overlap 규칙의 l=2 f/p1 제한과 실패 전파를 읽는다.
- [ ] **C2** root IDs, eigenfunction profiles, parameter graph, family diagnostics와 provenance를 분리한다.
- [ ] **C3** root polishing과 identity assignment를 독립 단계로 구현하고 complex phase-invariant comparison을 선택한다.
- [ ] **C4** 고정 parameter paths·max continuation steps·degenerate subspace dimension을 정한다.
- [ ] **C5** branch tracker, family diagnostics, ambiguity output과 normalization-independent comparisons를 구현한다.
- [ ] **C6** profile phase rotation, reversed frequency order, missing predecessor, duplicate root와 near degeneracy fixtures를 검증한다.
- [ ] **C7** avoided-crossing benchmark와 analytic radial node cases에서 physical-character/exact branch 구분을 확인한다.
- [ ] **C8** parameter step·radial sampling·overlap quadrature refinement에 labels와 uncertainties가 안정적인지 확인한다.
- [ ] **C9** fresh reviewer에게 frequency label을 숨긴 profiles와 equations를 제공하여 family 판정 근거를 검토하게 한다.
- [ ] **C10** identity state와 root state를 별도 저장하여 이름이 미정인 검증 root도 spectrum output에 보존한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_mode_identity.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** identity 증거가 경합하면 AMBIGUOUS_IDENTITY로 끝내고 가장 가까운 frequency에 강제 label을 붙이지 않는다.

**원전/입력:**

- https://arxiv.org/pdf/1402.5656
- https://arxiv.org/abs/gr-qc/9503014
- https://arxiv.org/pdf/gr-qc/9711088
- https://arxiv.org/pdf/gr-qc/0011093

## G14. 독립 benchmark·reference oracle

**선행:** G05, G06, G07, G08, G09, G10, G11 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** 서로 독립인 방정식/수치법/원전 fixture를 고정하여 full-GR sector별 정확성과 범위를 검증한다.

**이론 산출물:** benchmark source/input/closure/convention identity; analytic limits, published tables, independent discretization의 각각 다른 증거 역할.

**제안 파일 책임:**

- `benchmarks/fullgr/benchmark_matrix.json`
- `benchmarks/fullgr/source_lock.json`
- `reference/fullgr/`
- `python_frontend/tests/full_gr/test_benchmark_oracles.py`

**소비/생산 interface:**

- exports: `BenchmarkCase(source_version,input_identity,expected_kind,tolerance)`
- exports: `ReferenceResult(method,error,source_digest)`
- exports: `compare_benchmark(candidate,reference)`

**수용 조건:**

- **AC-G14-01 [NOT_RUN]** — radial, dipole, polar fluid, axial/polar spacetime, stratified/interface sector에 각각 최소 하나의 입력 identity가 완전한 oracle fixture가 존재한다.
- **AC-G14-02 [NOT_RUN]** — 원전 표의 rounding·EOS definition·G/c/solar mass convention을 기록하고 empirical fit을 exact oracle로 사용하지 않는다.
- **AC-G14-03 [NOT_RUN]** — production과 다른 discretization 또는 equation formulation인 reference가 고정 문제에서 사전 error target 이내 합의하고 공유 코드 영역을 공개한다.
- **AC-G14-04 [NOT_RUN]** — missing EOS/crust/closure 원전 fixture는 BLOCKED_INPUT으로 남으며 unrelated case PASS로 해당 mode family claim을 대체하지 않는다.

### G14 이론 연구 10단계

- [ ] **R1** 검증할 정확한 model/sector/window/observable과 reference independence의 의미를 정의한다.
- [ ] **R2** KR01 Table A.18–20, AK98 Appendix A, KHA15 Table I, TL20 interface 조건과 complex-mode 원전을 source lock한다.
- [ ] **R3** analytic identity, published rounded numbers, independent numerical agreement, physical model realism을 다른 evidence level로 나눈다.
- [ ] **R4** analytic polytrope와 realistic EOS를 비교해 재현 가능한 analytic cases를 우선하고 realistic source acquisition은 별도 obligation으로 둔다.
- [ ] **R5** 원전 units·density definition·time normalization·mode naming을 canonical schema로 변환한다.
- [ ] **R6** 각 reference가 production 구현과 공유하는 EOS/background/linear algebra를 조사해 실제 독립 검증 범위를 한정한다.
- [ ] **R7** weak-field limit, near-neutral radial, strongly damped w, low-g, sharp interface를 판별하는 소수 fixed cases를 선택한다.
- [ ] **R8** table mismatch가 input reconstruction인지 numeric/physics error인지 분류하고 허용오차를 결과에 맞춰 사후 조정하지 않는다.
- [ ] **R9** fixture input hashes, uncertainty, expected status와 comparison formula를 machine-readable 계약으로 만든다.
- [ ] **R10** 검증 가능한 claim matrix와 blocked source list를 release gate에 전달하고 모든 mode 완전성을 표 몇 개로 주장하지 않는다.

### G14 코딩 연구 10단계

- [ ] **C1** 기존 Cowling benchmark matrix와 evidence receipts를 읽고 GR에서 재사용 가능한 background-only 증거를 구분한다.
- [ ] **C2** 각 new benchmark의 source bytes, EOS closures, reference program과 expected result 의존성을 기록한다.
- [ ] **C3** radial SL, exterior continued fraction, independent polar collocation 등 서로 다른 oracle 경로를 선정한다.
- [ ] **C4** 고정 fixture 수와 target tolerances·CPU budget를 정하고 새로운 문헌 발견이 자동 benchmark 증식으로 이어지지 않게 한다.
- [ ] **C5** source importer, independent reference drivers, canonical unit converter와 comparison reports를 구현한다.
- [ ] **C6** wrong density definition, kHz/rad-second, missing crust, stale reference hash와 duplicated shared implementation을 검출한다.
- [ ] **C7** source-locked fixed fixtures에서 production/reference/published values를 실제 실행하여 observables별 합의 범위를 기록한다.
- [ ] **C8** reference 자체의 mesh·precision·surface/exterior uncertainty를 측정해 candidate error와 구분한다.
- [ ] **C9** fresh reviewer는 oracle independence와 source reconstruction 충분성만 확인하고 다른 검증 loop를 자동 생성하지 않는다.
- [ ] **C10** raw inputs·outputs·commands·version·errors·blocked cases를 release-ready evidence packet으로 저장한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_benchmark_oracles.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 필수 family의 complete input 또는 independent oracle가 없으면 해당 claim은 BLOCKED_VALIDATION이다. 쉬운 다른 fixture를 추가하여 mandatory claim을 우회하지 않는다.

**원전/입력:**

- https://arxiv.org/pdf/gr-qc/0011093
- https://adsabs.harvard.edu/pdf/1970ApJ...159..847C
- https://arxiv.org/pdf/gr-qc/9711088
- https://arxiv.org/pdf/1402.5656
- https://arxiv.org/pdf/2003.01259
- https://arxiv.org/abs/gr-qc/9503014
- https://doi.org/10.1103/PhysRevD.48.3467

## G15. 독립 시간영역·응답·late-time tail 검증

**선행:** G07, G08, G09, G10 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** constraint-consistent linear Einstein–matter IVP로 QNM frequency solver를 독립 확인하고 excitation·prompt response·tail을 분리한다.

**이론 산출물:** hyperbolic/constraint evolution, wave extraction, physical initial data, QNM residues versus excitation amplitudes, branch-cut tail의 응답 분해.

**제안 파일 책임:**

- `theory/fullgr/time_domain.md`
- `reference/fullgr/time_domain/`
- `python_frontend/compose_modes/response.py`
- `python_frontend/tests/full_gr/test_time_domain.py`

**소비/생산 interface:**

- exports: `InitialData(constraint_solution,fluid,metric)`
- exports: `evolve_linear(problem,time_window,boundary)`
- exports: `extract_waveform(radius_or_null_infinity)`
- exports: `fit_modes_and_tail(waveform,fit_windows)`

**수용 조건:**

- **AC-G15-01 [NOT_RUN]** — initial-data constraints와 evolution constraint residual이 independent mesh/time-step refinement에 따라 수렴한다.
- **AC-G15-02 [NOT_RUN]** — frequency-domain mode 중 time-domain에서 해상 가능한 고정 subset의 complex frequency가 time-window·resolution·extraction uncertainty 내 합의한다.
- **AC-G15-03 [NOT_RUN]** — 여러 initial data에서 frequencies는 동일하고 excitation amplitudes는 달라질 수 있음을 확인하여 root existence와 observability를 구분한다.
- **AC-G15-04 [NOT_RUN]** — late-time tail·prompt signal·outer-boundary reflection을 mode로 오분류하지 않고 fit window, causal time limit와 residual spectrum을 기록한다.

### G15 이론 연구 10단계

- [ ] **R1** 선형 IVP와 외부 response를 정의하고 nonlinear merger simulation 또는 generic initial data completeness와 구분한다.
- [ ] **R2** Allen–Andersson–Kokkotas–Schutz evolution formulation 및 Ching 등의 long-range tail 분석을 source lock한다.
- [ ] **R3** QNM frequency, residue, source-dependent excitation, power-law tail과 numerical boundary reflection을 별도 관측량으로 둔다.
- [ ] **R4** time-domain finite difference/spectral evolution과 frequency-domain shooting의 공유 부분을 최소화하는 독립 경로를 선택한다.
- [ ] **R5** constraint-compatible initial data와 extraction master variable, outgoing condition 및 causal boundary-arrival time를 유도한다.
- [ ] **R6** vacuum analytic propagation과 energy/flux balance를 독립적으로 확인하며 QNM divergent norm을 global finite energy로 쓰지 않는다.
- [ ] **R7** fluid-led와 spacetime-led 두 initial data 및 late-time tail을 드러내는 pulse로 excitation과 spectrum의 차이를 판별한다.
- [ ] **R8** FFT peak 부재를 mode 부재로 주장하지 않고 damping·overlap·finite observation duration에 따른 detectability 한계를 판정한다.
- [ ] **R9** time-step, causal window, extraction radius, fit range, model order와 uncertainty를 response API로 전달한다.
- [ ] **R10** 해상된 mode cross-check와 unresolved damping/tail evidence를 release matrix에 연결한다.

### G15 코딩 연구 10단계

- [ ] **C1** 현재 frequency-domain modules의 공유 geometry/units를 읽고 독립 IVP 코드 경계를 문서화한다.
- [ ] **C2** initial constraints, evolution, interface handling, outer boundary, extraction, ringdown fitting의 의존성을 나눈다.
- [ ] **C3** production ODE와 다른 discretization 및 variable set을 채택하고 fit는 linear prediction/Prony와 frequency-domain 후보를 비교한다.
- [ ] **C4** 고정 initial-data pair·mesh/time-step ladder·최대 관측기간·외부 경계 위치를 resource budget 안에서 정한다.
- [ ] **C5** linear IVP, constraint monitor, waveform extraction 및 prompt/QNM/tail fit report를 구현한다.
- [ ] **C6** constraint-violating data, reflected pulse, sampling alias, inappropriate fit window와 decaying noise fixtures를 검출한다.
- [ ] **C7** 해상 가능한 fixed QNM subset과 frequency-domain 결과를 비교하며 unexcited modes는 검증 실패가 아닌 미관측으로 기록한다.
- [ ] **C8** spatial/time resolution·extraction radius·outer boundary·fit window 변화로 frequency/damping systematic을 추정한다.
- [ ] **C9** fresh reviewer는 long-time tail을 extra discrete mode로 오인하는 fit와 boundary causality를 검토한다.
- [ ] **C10** waveform·initial data·fit residual·convergence·causal limits를 보존하고 spectral completeness 근거와 별도 인계한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_time_domain.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** time window가 damping/tail을 분해할 만큼 길지 않으면 RESPONSE_UNRESOLVED를 반환한다. waveform peak 수를 전체 mode 수로 바꾸지 않는다.

**원전/입력:**

- https://arxiv.org/abs/gr-qc/9704023
- https://arxiv.org/pdf/gr-qc/9507034

## G16. 복소 고유주파수의 통합 오차 예산

**선행:** G12, G13, G14, G15 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** 진동 주파수와 감쇠·성장률의 정확도를 분리하고 모델·수치·참조 오차를 추적 가능한 예산으로 산출한다.

**이론 산출물:** 비자기수반 eigenproblem의 조건수·잔차·모드 분리와 관측량 오차의 관계 및 약감쇠/근축퇴/near-neutral 영역에서의 유효한 오차 해석.

**제안 파일 책임:**

- `python_frontend/compose_modes/error_budget.py`
- `specs/full_gr/error_budget_matrix.json`
- `python_frontend/tests/full_gr/test_error_budget.py`
- `artifacts/full_gr/G16/`

**소비/생산 interface:**

- exports: `ErrorBudget(omega_real,omega_imag,components,conditioning,domain,estimated_not_rigorous)`
- exports: `AccuracyDecision(mode_id,frequency_status,damping_status,model_scope)`

**수용 조건:**

- **AC-G16-01 [NOT_RUN]** — 대표 radial/polar/axial 및 low-frequency·고차·interface 사례에서 배경/EOS/center/surface/interior/exterior/search/roundoff 오차를 구별하고 측정되지 않은 항을 UNKNOWN으로 남긴다.
- **AC-G16-02 [NOT_RUN]** — Reω와 Imω의 수렴을 각각 평가하고 Imω의 부호·크기가 불확실한 경우 τ를 확정하지 않으며 near-neutral fixture에서 절대 오차 구간이 0을 포함함을 올바르게 처리한다.
- **AC-G16-03 [NOT_RUN]** — G14 독립 참조와 G15 시간영역의 해상도·관측창 오차를 포함하여 동일 모델·정규화·BC의 합의 여부를 판정하며 단순 local root tolerance를 총오차로 사용하지 않는다.
- **AC-G16-04 [NOT_RUN]** — 같은 declared domain에서 해상도/precision/외부영역을 바꾼 두 수준 이상 비교와 추가 판별 수준이 필요할 경우 그 이유를 남기고, 각 목표 오차의 통과·미해결 결과를 그대로 보존한다.

### G16 이론 연구 10단계

- [ ] **R1** 목표 관측량을 Reω, Imω, f, amplitude e-folding time, 모드 residue로 구분하고 각 상대·절대 정확도 목표를 계산 전에 고정한다.
- [ ] **R2** G12의 low-frequency·overtone evidence, G13의 branch ambiguity, G14 참조 입력, G15 시간영역 창/추출 오차를 재사용할 조건을 확인한다.
- [ ] **R3** 모델 선택 오차, EOS 표현 오차, equilibrium 오차, ODE/PDE 이산화 오차, 외향 BC 오차, nonlinear eigenroot 오차, 부동소수점 오차를 구별한다.
- [ ] **R4** residual/derivative 추정, 양쪽 eigenvector 조건수, refinement differences의 상보성을 비교하고 각 방법이 실패하는 near-degeneracy와 작은 Imω를 표기한다.
- [ ] **R5** 간단한 고립근에서 δω≈−δD/D′와 해당 유효 조건을 유도하고, multiple/near-defective root에서는 단일근 공식을 적용하지 않는 판정식을 만든다.
- [ ] **R6** D의 비영 해석적 재정규화가 근은 보존하지만 잔차 크기와 추정량을 바꾸는지 검사하여 물리 정규화·조건수 의존성을 명시한다.
- [ ] **R7** 알려진 해와 pole/near-double-root toy에서 추정량의 실패·성공을 계산하고, 이는 GR 오차 예산의 기법 검산임을 명시한다.
- [ ] **R8** 결과별 수치 정확도와 감쇠 정확도를 따로 채택하며 reference disagreement, identity ambiguity, unresolved damping을 한 개 PASS로 합치지 않는다.
- [ ] **R9** 허용 오차·측정값·비교 근거·잔여 unknown을 ErrorBudget 계약으로 옮기고 새 모델에 예산을 재사용할 수 있는 범위를 적는다.
- [ ] **R10** 오차 표·원시 refinement 실행·독립 비교·실패 사례를 묶어 G18/G19가 실제 통과 범위를 인용하게 한다.

### G16 코딩 연구 10단계

- [ ] **C1** 같은 source/closure/BC/sector/complex-domain identity를 가진 기준 결과를 선정하고 각 실행의 목표와 resource ceiling을 기록한다.
- [ ] **C2** EOS sampling, center start, physical surface expansion, interior propagator, exterior asymptotic map, contour/root polish, precision controls를 실제 옵션·함수에 연결한다.
- [ ] **C3** 한 번에 변하는 주 원인과 상호작용을 구분하는 bounded refinement matrix를 만들고 반복되는 동일 계산은 cache로 재사용한다.
- [ ] **C4** 2개 process worker를 기본으로 사용하며 memory pilot 뒤 상한을 확정하고 외부 domain·precision 증가가 예산을 넘으면 미해결로 종료한다.
- [ ] **C5** Re/Im 성분별 예산과 null/unknown-safe 집계기를 구현하고 모델오차를 임의 숫자 0으로 채우지 않는다.
- [ ] **C6** neutral mode, sign-uncertain damping, missing component, contaminated reference, unit mismatch, near-double-root에 대한 focused tests를 실행한다.
- [ ] **C7** 독립 GR 참조 및 시간영역 모드의 같은 boundary/model 여부를 확인하고 Cowling–GR 차이를 수치오차가 아닌 모델 차이로 기록한다.
- [ ] **C8** 정확도에 따른 CPU·wall·memory와 achieved Re/Im errors를 함께 보고하며 requested tolerance와 measured accuracy를 구분한다.
- [ ] **C9** 한 차례 오차예산 검토에서 누락된 지배항·부호불확실성·reference correlation을 확인하고 해당 사례만 재검증한다.
- [ ] **C10** error budget artifact, 실행 명령, 환경, 입력 hashes, 사용 가능한 accuracy envelope와 failed cases를 G19 release 입력으로 보존한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_error_budget.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 미해결 damping·conditioning을 주파수 정확도로 덮지 않는다. 예산 초과 또는 reference 모델 불일치는 해당 정확도 claim을 unresolved로 끝내며 허용 오차를 사후 확대하지 않는다.

**원전/입력:**

- repo:c78870f9127ef657a88f54751b6887bf5d3a5558:python_frontend/compose_eos/root_conditioning.py
- repo:c78870f9127ef657a88f54751b6887bf5d3a5558:python_frontend/compose_cowling/run_contract.py
- plan:G12
- plan:G13
- plan:G14
- plan:G15

## G17. 일반 스펙트럼 API·재개·빌드 계약

**선행:** G00, G11, G13 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** 고정 f/p1 scalar 결과를 일반 복소 모드·스펙트럼 영역·연속 응답을 담는 API로 확장하고 재현 가능한 로컬 실행과 재개를 지원한다.

**이론 산출물:** 물리 문제 identity, 수치 root identity, 모드 label identity를 구분하는 결과 의미론과 정상·감쇠·성장·영모드·연속 스펙트럼 표현.

**제안 파일 책임:**

- `python_frontend/compose_modes/contracts.py`
- `python_frontend/compose_modes/run.py`
- `python_frontend/compose_modes/cli.py`
- `python_frontend/compose_modes/provenance.py`
- `python_frontend/tests/full_gr/test_public_contract.py`

**소비/생산 interface:**

- exports: `solve_spectrum(background,perturbation,spectral_domain,accuracy)`
- exports: `compute_response(background,source,boundary,frequency_domain)`
- exports: `run_request(config,output_dir)`
- exports: `resume_run(run_dir)`
- exports: `SpectralResult(modes,regions,zero_subspaces,continua,response,execution,provenance)`

**수용 조건:**

- **AC-G17-01 [NOT_RUN]** — 기존 compose-cowling v1의 의미를 보존하면서 새 API가 임의 길이의 modes[]와 복소ω, explicit sector/ell/m, 독립 root·identity·accuracy 상태를 round-trip한다.
- **AC-G17-02 [NOT_RUN]** — 지정 영역에 근이 없다는 검증, 탐색 미완료, 물리 입력 거부, 환경 실패, unresolved label, 연속스펙트럼 결과가 구별되어 출력되고 어느 경우도 null을 0Hz로 바꾸지 않는다.
- **AC-G17-03 [NOT_RUN]** — 동일 입력은 검증된 완료 결과를 재사용하고 EOS/closure/BC/complex-domain/sheet/precision/kernel 변경과 interrupted commit은 영향을 받는 계산을 재수행하며 과거 attempt를 보존한다.
- **AC-G17-04 [NOT_RUN]** — 실제 clean install에서 API와 CLI의 동일 사례 결과·provenance가 일치하고 source/build/data closure, 명시적 backend, finite error/status 처리, process isolation이 검증된다.

### G17 이론 연구 10단계

- [ ] **R1** 사용자 요청을 주어진 모델에서의 spectrum solve, forced response, branch tracking 세 연산으로 나누고 각 연산의 성공 의미를 고정한다.
- [ ] **R2** 기존 production_contract, run_contract receipt/reuse, worker의 f/p1 제한과 G11/G13의 복소근·identity 결과를 읽어 보존할 계약과 새 필드를 구분한다.
- [ ] **R3** 배경 모델·operator·BC·주파수 sheet·root와 label의 동치 관계를 정의하며 eigenfunction phase/gauge 차이를 byte mismatch와 혼동하지 않는다.
- [ ] **R4** 고정 mode-name map, generic modes[]+alias, opaque solver dump를 비교하고 generic record와 명시적 compatibility alias를 선택한다.
- [ ] **R5** exp(−iωt)에서 f=Reω/2π, amplitude rate=−Imω, damped τ=1/(−Imω)의 사상을 유도하고 unstable/neutral/uncertain 결과의 표현을 정의한다.
- [ ] **R6** m/−m, harmonic phase, units, real/complex conjugation, near-zero damping, degenerate subspace가 serialization·cache identity에 주는 영향을 확인한다.
- [ ] **R7** 임의 pole list·빈 count-matched domain·continuum·unstable root의 작은 완전 예제를 직렬화/복원하여 의미 손실이 없는지 검산한다.
- [ ] **R8** 실행 완료, root 발견, label 식별, 오차목표 통과, 영역 count 합의를 독립 상태로 채택하고 aggregate status는 사용자가 요청한 claim만 결합한다.
- [ ] **R9** request/result JSON schema와 semantic validator의 책임을 나누고 이론상 admissible하지만 미구현인 조합은 UNSUPPORTED_MODEL로 전달한다.
- [ ] **R10** 공개 API 예제·결과 해석·reproduction 계약과 dependency identity를 기록하여 G18/G19가 실제 설치본으로 실행하도록 한다.

### G17 코딩 연구 10단계

- [ ] **C1** 기존 compose-cowling v1 accepted/unresolved/error 예제와 재개 규칙을 기준으로 고정하고 새 CLI 이름·schema version을 명시한다.
- [ ] **C2** run_contract의 source receipt·atomic commit marker·process worker를 공통 infrastructure로 추출할 영향 범위를 정하고 기존 수치 경로는 보존한다.
- [ ] **C3** complex numbers는 real/imag/unit 객체로 저장하고 modes/regions/continua를 별도 collection으로 유지하며 strict finite numeric validation을 적용한다.
- [ ] **C4** 입력 크기·case 수·contour budget·process workers를 명시적으로 제한하고 restart granularity를 background/operator/domain/case 단위 dependency로 설계한다.
- [ ] **C5** 완결된 run/resume/inspect API와 CLI를 작성하고 unsupported coupling·missing compiler·incomplete region의 typed error를 구현한다.
- [ ] **C6** JSON round-trip, unknown field/version, duplicate IDs, interrupted marker, changed source/BC/closure/domain/precision, failed worker, mixed-case 상태를 집중 테스트한다.
- [ ] **C7** API/CLI가 같은 실제 kernel·convention·BC를 호출하는지 mode/operator receipt로 확인하고 silent Cowling fallback을 탐지한다.
- [ ] **C8** clean wheel/sdist 설치 후 immutable source/data closure와 재개 비용·cache hit를 측정하고 parser benchmark를 과학 solver 속도로 보고하지 않는다.
- [ ] **C9** 공개 계약을 한 차례 검토하여 positive-only legacy restriction 잔재와 τ 부호·uncertainty 손실을 고치고 영향받은 테스트만 반복한다.
- [ ] **C10** 설치·실행·재개 예제, 검증 로그, 실제 source/binary hashes, exit semantics를 인계하고 저작권/배포 상태를 runtime 성공과 별도로 기록한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_public_contract.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 지원하지 않는 모델은 낮은 물리 모델로 자동 대체하지 않는다. 기존 API에 breaking change가 필요하면 새 version으로 한정하며 기록되지 않은 compatibility 약속을 만들지 않는다.

**원전/입력:**

- repo:c78870f9127ef657a88f54751b6887bf5d3a5558:python_frontend/compose_cowling/run_contract.py
- repo:c78870f9127ef657a88f54751b6887bf5d3a5558:python_frontend/compose_cowling/_run_worker.py
- repo:c78870f9127ef657a88f54751b6887bf5d3a5558:python_frontend/compose_eos/production_contract.py
- plan:G11
- plan:G13

## G18. 유한 검증 캠페인·정확도 일치 성능 측정

**선행:** G16, G17 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** 고정 benchmark cohort를 실제 설치본에서 실행하여 지원 범위, 실패율, 재현성, 자원 비용을 보고한다.

**이론 산출물:** 검증 cohort가 capability 행렬의 어떤 물리·수치 축을 대표하는지와 관측된 성능을 일반화할 수 있는 범위.

**제안 파일 책임:**

- `specs/full_gr/campaign_matrix.json`
- `scripts/full_gr/run_campaign.py`
- `python_frontend/compose_modes/campaign.py`
- `artifacts/full_gr/G18/`
- `python_frontend/tests/full_gr/test_g18_acceptance.py`

**소비/생산 interface:**

- exports: `CampaignCase(capability,source,spectral_domain,accuracy,expected_disposition)`
- exports: `CampaignReport(science,coverage,cost,failures,provenance)`

**수용 조건:**

- **AC-G18-01 [NOT_RUN]** — radial/ell1/polar/axial, smooth/jump, low/high-frequency, accepted/unresolved/invalid-input 축을 포함하는 고정 case matrix를 실행하고 모든 시도와 disposition을 분모에 포함한다.
- **AC-G18-02 [NOT_RUN]** — 동일 accuracy target의 반복실행과 1/2 process 비교에서 Reω·Imω·count/identity 결과의 정당한 동치 기준을 통과하거나 차이를 기록한다.
- **AC-G18-03 [NOT_RUN]** — wall·CPU·peak memory·solver evaluations·수렴 실패와 host/compiler/thread 정보를 실제 측정하며 사전 추정과 관측 speedup을 구분한다.
- **AC-G18-04 [NOT_RUN]** — 한 번의 interrupted/resume 검증과 offline installed 실행을 포함하고 미검증 사례를 통과 통계에 포함하지 않으며 raw evidence와 compact index를 재개 가능하게 보존한다.

### G18 이론 연구 10단계

- [ ] **R1** 캠페인의 질문을 '명시된 accuracy에서 어떤 지원 사례를 얼마의 비용으로 해결하는가'로 고정하고 모든 EOS·무한 overtone의 일반 성능을 주장하지 않는다.
- [ ] **R2** G14 benchmark provenance, G16 per-mode error envelope, G17 installed API/exit 상태를 재사용하고 기존 Cowling 속도 수치는 비교 배경으로만 보존한다.
- [ ] **R3** workload size를 radial/angular resolution, spectral region, damping scale, interface count, root multiplicity와 필요한 precision으로 정의한다.
- [ ] **R4** 전체 직교조합 폭발과 대표 위험축 설계를 비교하고 capability당 최소 양성·음성·경계 사례를 포함하는 유한 matrix를 택한다.
- [ ] **R5** total/accepted/time-to-valid-root 비용 지표의 분모를 정의하고 실패·검증시간을 제외한 허위 throughput이 나오지 않게 계산식을 적는다.
- [ ] **R6** 서로 다른 physics, residual tolerance, mode set, Imω 정확도를 맞추지 않은 속도 비교가 공정하지 않은 경우를 검사한다.
- [ ] **R7** 작은 pilot에서 메모리/실행시간 분포를 측정하여 1/2 worker schedule과 case timeout이 정한 상한 안에 드는지 확인한다.
- [ ] **R8** measured scaling은 해당 host·cohort 범위에만 채택하고 실패가 특정 stiffness·boundary·conditioning에 집중되면 원인축을 보고한다.
- [ ] **R9** 성능·정확도·지원 범위를 같은 row에 기록하는 report 계약과 사용자가 사례 선택에 활용할 권고를 작성한다.
- [ ] **R10** 캠페인 matrix를 동결한 채 결과를 G19로 전달하고 누락된 신규 모델은 새 노드로 자동 편입하지 않는다.

### G18 코딩 연구 10단계

- [ ] **C1** benchmark matrix와 expected disposition을 실행 전에 hash 고정하고 successful case만 선택하는 사후 subset 변경을 금지한다.
- [ ] **C2** 공개 API run/resume과 native worker counters를 연결해 per-case source/build/config/physics identity가 report로 전파되게 한다.
- [ ] **C3** process isolation, BLAS thread 제한, bounded queue, immutable case outputs를 적용하고 shared DVODE COMMON에 thread 병렬을 걸지 않는다.
- [ ] **C4** pilot 후 결정된 worker2 이하·case timeout·total CPU/wall/memory 상한과 checkpoint 주기를 적용하고 초과 시 결과를 부분완료로 남긴다.
- [ ] **C5** campaign runner가 모든 case 결과·log·timing·resource·coverage를 수집하고 compact report와 complete evidence index를 생성하게 한다.
- [ ] **C6** mixed exit, worker crash, interrupted result, stale cache, missing receipt의 accounting 테스트와 실제 작은 end-to-end 캠페인을 실행한다.
- [ ] **C7** worker 수 변경으로 복소 root 목록·contour counts·constraint residual·branch labels가 변하는지 의미론적 동치 기준으로 비교한다.
- [ ] **C8** paired repeated 1/2-worker timing과 dispersion을 보고하며 cold build·warm compute·validation 비용을 분리한다.
- [ ] **C9** 한 차례 결과 검토에서 누락분모, accuracy mismatch, 중복 shared-memory RSS 해석, cache 속도 과장을 수정한다.
- [ ] **C10** 명령·환경·cohort hashes·all-attempt reports·재개 지점을 보존하고 검증된 보존 이후 task-owned 임시 디렉터리를 정리한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_g18_acceptance.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 자원 상한을 넘는 확대 탐색을 자동 계속하지 않는다. 실패 사례를 제거해 성능표를 다시 만들지 않으며 모든 증분 evidence를 보존한 뒤 bounded 종료한다.

**원전/입력:**

- repo:c78870f9127ef657a88f54751b6887bf5d3a5558:docs/production/RESEARCH_SOLVER_USER_GUIDE.md
- repo:c78870f9127ef657a88f54751b6887bf5d3a5558:fortran_eos/src/compose_eos_cowling_dvode.f90
- plan:G16
- plan:G17

## G19. 구대칭 full-GR 연구용 릴리스

**선행:** G16, G17, G18 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** 구대칭 full-GR에서 실제 검증한 sector·물질·경계·스펙트럼 영역을 사용자에게 재현 가능한 첫 릴리스로 제공한다.

**이론 산출물:** 구대칭 GR 선형 spectrum solver의 정확한 지원 정리 형식: 입력 가정, 계산 결과 class, 검증 evidence, 유효 정확도와 남은 미해결 영역.

**제안 파일 책임:**

- `docs/full_gr/SPHERICAL_GR_USER_GUIDE.md`
- `docs/full_gr/SPHERICAL_RELEASE_CLAIMS.md`
- `scripts/full_gr/build_candidate.py`
- `artifacts/full_gr/G19/release_manifest.json`
- `python_frontend/tests/full_gr/test_g19_acceptance.py`

**소비/생산 interface:**

- exports: `ReleaseClaim(capability,mandatory_evidence,accuracy_envelope,status)`
- exports: `ReproductionPacket(source,input,build,commands,claims,known_failures)`

**수용 조건:**

- **AC-G19-01 [NOT_RUN]** — 구대칭 mandatory capability 행렬의 각 claim이 실제 operator·BC·독립 benchmark·오차예산·installed 결과에 연결되고 missing/failed evidence가 있으면 해당 claim을 지원으로 발표하지 않는다.
- **AC-G19-02 [NOT_RUN]** — 새로 추출한 candidate에서 radial·polar·axial·저주파/고차·interface 중 릴리스 mandatory 대표와 오류/미해결 사례를 재현하며 설치·재개·결과 해석 문서가 실행 결과와 일치한다.
- **AC-G19-03 [NOT_RUN]** — legacy Cowling v1 결과와 새 GR 결과를 별도 물리 모델로 표시하고 기존 strict migration 실패·source 제한·public redistribution 상태를 보존한다.
- **AC-G19-04 [NOT_RUN]** — 지원 범위·정확도·미해결 문제·유한 영역 count 의미를 명시한 release manifest와 complete evidence를 보존하고 source/build artifact identity를 검증한 뒤 작업 임시 파일을 정리한다.

### G19 이론 연구 10단계

- [ ] **R1** 첫 릴리스의 주장을 비회전 구대칭 지정 EOS/closure와 선형 GR 경계값 문제의 검증된 sector로 고정한다.
- [ ] **R2** G16 accuracy envelope, G17 public contract, G18 all-attempt campaign을 읽고 기존 production-v1 claim과 달라진 물리 가정을 추적한다.
- [ ] **R3** radial instability, oscillatory fluid pole, spacetime QNM, zero-frequency subspace, finite-domain count를 각각 다른 output claim으로 나눈다.
- [ ] **R4** 전체프로그램 완료 대기와 구대칭 독립 릴리스의 장단점을 비교하고 검증된 구대칭 결과를 먼저 연구에 쓸 수 있는 경로를 선택한다.
- [ ] **R5** claim→assumption→operator→BC→reference→uncertainty→installed artifact의 유향 연결을 구성하고 missing edge가 해당 claim admission을 막도록 한다.
- [ ] **R6** 'full GR'가 rotation/multiphysics/full nonlinear NR까지 함의하거나 finite contour count가 전체 spectrum completeness로 읽히지 않는지 검토한다.
- [ ] **R7** 독립 재현자가 사용할 대표 입력·명령·expected disposition을 실제 candidate 기준으로 검산한다.
- [ ] **R8** 모든 mandatory scoped science claim이 통과할 때만 구대칭 연구용 ready를 부여하고 licensing/legacy compatibility를 별도 상태로 판정한다.
- [ ] **R9** 사용자가 물리 모델·mode family·주파수 영역·정확도를 선택하고 결과의 damping/uncertainty를 해석할 수 있는 안내를 작성한다.
- [ ] **R10** 구대칭 릴리스의 immutable source/evidence boundary를 보존하고 확장 노드가 이 경계를 입력으로 재사용하게 한다.

### G19 코딩 연구 10단계

- [ ] **C1** G16–G18 통과한 실제 source revision을 pin하고 릴리스 중 수치 수정이 발생하면 영향받은 evidence만 갱신한다.
- [ ] **C2** 설치 package의 runtime kernel·EOS fixtures·schema·examples·reference receipts가 manifest에 완전히 포함되는지 경로 책임을 정한다.
- [ ] **C3** source/wheel/dependency/input/commands를 담는 local candidate와 공개 가능한 문서/evidence의 경계를 라이선스 근거에 따라 구분한다.
- [ ] **C4** fresh venv와 한 번의 bounded reproduction campaign 자원을 할당하고 기존 전수캠페인을 중복 재실행하지 않는다.
- [ ] **C5** candidate assembler, manifest, user guide, reproducibility driver와 mandatory claim selector를 완결한다.
- [ ] **C6** candidate payload hashes, wheel/sdist closure, clean install, expected positive/error/unresolved cases, changed-input restart를 실제 확인한다.
- [ ] **C7** 설치본의 대표 GR eigenvalues·matching/constraint/outgoing residuals와 G16 예산이 source 실행과 양립하는지 확인한다.
- [ ] **C8** release report에 measured Re/Im errors, tested l/overtone/domain/material range와 비용을 기재하고 달성되지 않은 목표를 그대로 남긴다.
- [ ] **C9** 한 차례 release review에서 과장된 capability·누락 source/BC·미해결 damping을 수정하고 재검증은 바뀐 주장에 한정한다.
- [ ] **C10** source commit·actual binary·입력·재현 기록을 보존하고 승인된 게시를 수행한 뒤 확인된 task-owned worktree/cache/중복 사본만 정리한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_g19_acceptance.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** mandatory 구대칭 claim이 실패하면 READY가 아니라 BLOCKED 또는 PARTIAL_SCOPED로 종료한다. licensing blocker는 공개 배포만 차단하며 실제 수치 결과의 유효성과 구분한다.

**원전/입력:**

- repo:c78870f9127ef657a88f54751b6887bf5d3a5558:docs/production/RELEASE_CLAIMS_AND_LIMITS.md
- repo:c78870f9127ef657a88f54751b6887bf5d3a5558:docs/production/REPRODUCE_RELEASE.md
- plan:G16
- plan:G17
- plan:G18

## G20. 느린 회전 배경과 근사차수

**선행:** G03, G04 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** 균일 회전 별의 frame dragging O(Ω)와 변형 O(Ω²)를 일관되게 계산하고, 적용 가능한 spin 구간을 오차로 판정한다.

**이론 산출물:** Hartle 배경식과 중심/표면/진공 matching 유도 / 좌표 gauge와 회전차수별 M,J,Q,R 변환표 / TOV 및 weak-field 회전 극한

**제안 파일 책임:**

- `docs/full_gr/theory/slow_rotation_background.md`
- `fortran_modes/src/background/slow_rotation.f90`
- `python_frontend/tests/full_gr/test_slow_rotation_background.py`

**소비/생산 interface:**

- exports: `SlowRotationBackground(tov_id, omega_rad_s, expansion_order, gauge_id)`
- exports: `background.evaluate(r,theta, derivative_order) -> metric,matter,order_ledger`
- exports: `background.error_budget -> truncation_and_discretization`

**수용 조건:**

- **AC-G20-01 [NOT_RUN]** — Ω=0에서 G03 TOV metric/matter를 input precision과 solver tolerance 내 재현하고, J가 Ω에 홀수·구조변형이 Ω에 짝수임을 확인한다.
- **AC-G20-02 [NOT_RUN]** — 중심 regularity와 표면에서 bar_omega 및 도함수의 matching을 만족하며 외부 frame dragging 2GJ/(c²r³)로 읽은 J가 내부 적분 결과와 일치한다.
- **AC-G20-03 [NOT_RUN]** — 동일 central density의 적어도 세 작은 spin 값에서 O(Ω), O(Ω²) 잔차가 채택한 다음 차수와 일관되며, 배경 근사오차를 수치오차와 분리한다.
- **AC-G20-04 [NOT_RUN]** — M,J,Q,polar/equatorial radius의 문헌 또는 독립 회전평형 비교 fixture를 고정하고, 예산 밖 spin 요청은 명시적 APPROXIMATION_OUT_OF_RANGE로 반환한다.

### G20 이론 연구 10단계

- [ ] **R1** exp(i m φ−iωt), Ω의 좌표시간 의미, metric ν/λ 정의를 고정하고 uniform rotation의 O(Ω²)까지가 이번 배경 계약임을 선언한다.
- [ ] **R2** Hartle 원전의 정적 metric exponent와 G03 컨벤션 대응표를 작성하고 frame-dragging 및 second-order surface-displacement 식을 식별한다.
- [ ] **R3** barotrope, stationary axisymmetry, small Ω와 중심밀도 고정/바리온수 고정 sequence 차이를 명시하여 M 보정의 의미를 고정한다.
- [ ] **R4** Hartle 좌표 배경과 2D equilibrium adapter를 비교하고, 이 노드에서는 perturbative 배경을 선택하되 2D 결과를 G22 검증자로 둔다.
- [ ] **R5** j=exp(−ν−λ), bar_omega=Ω−omega_fd에 대해 d[r⁴j bar_omega′]/dr+4r³j′bar_omega=0을 컨벤션에 맞게 유도하고 second-order l=0,2 소스를 도출한다.
- [ ] **R6** 진공해 omega_fd=2GJ/(c²r³), 중심 bar_omega′(0)=0 및 I=J/Ω의 차원을 직접 확인한다.
- [ ] **R7** 같은 TOV 별에서 Ω,Ω/2,Ω/4를 써 구조변형과 잔여 Einstein 방정식의 spin-order scaling을 계산하도록 fixture를 설계한다.
- [ ] **R8** 수치 잔차가 작아도 truncation-order 오차가 크면 사용 불가로 판정하고, 중심밀도/바리온수 sequence 혼동을 입력 오류로 분류한다.
- [ ] **R9** 배경 출력에 expansion_order, coordinate_gauge, sequence_constraint, surface_displacement, estimated_rotation_error를 필수로 넣는다.
- [ ] **R10** G21에 사용할 frame-dragging profile과 G22 비교용 M/J/Q/radius 정의를 고정된 source/derivation identity로 인계한다.

### G20 코딩 연구 10단계

- [ ] **C1** G03 TOV fixture와 metric/time normalization 증거를 읽고 Ω=0의 expected payload를 reference로 보존한다.
- [ ] **C2** 배경 evaluator와 surface representation의 소비자를 찾아 1D TOV 타입의 필드를 임의 덮어쓰지 않는 SlowRotationBackground 타입을 설계한다.
- [ ] **C3** regular series initialization, first-order shooting 및 second-order source integration을 사용하고 surface-displacement gauge를 명시적으로 처리한다.
- [ ] **C4** 작은 spin 3개, radial refinement 3개 및 1개 independent reference로 고정한 실행행렬과 중단예산을 기록한다.
- [ ] **C5** frame-dragging BVP, second-order corrections, M/J/Q 추출과 물질 표면 좌표변환을 구현한다.
- [ ] **C6** Ω sign reversal, Ω=0, invalid expansion_order, 불완전 표면 데이터 및 unit mismatch를 검사한다.
- [ ] **C7** 진공 J 읽기와 내부 I 적분을 비교하고 weak-field inertia 및 선행 TOV 결과를 회수한다.
- [ ] **C8** 격자/ODE 오차와 Ω truncation 오차를 각각 바꾸어 측정하고 단일 tolerance 숫자로 합쳐 숨기지 않는다.
- [ ] **C9** 사용된 배경 차수와 G21이 요청하는 coupling 차수가 일치하는지 한 번 독립 검토한다.
- [ ] **C10** fixture·계산명령·소스 SHA·회전 적용구간을 저장하고 G21/G22가 재사용할 immutable background identity를 발행한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_slow_rotation_background.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 고정 배경 fixture와 차수 검증이 닫히면 종료한다. 데이터 부족은 BLOCKED_REFERENCE, 고spin truncation 실패는 범위 한계로 보존하며 higher-order 노드를 자동 추가하지 않는다.

**원전/입력:**

- https://doi.org/10.1086/149400
- https://arxiv.org/pdf/gr-qc/0008019
- https://einsteintoolkit.org/thornguide/EinsteinInitialData/Hydro_RNSID/documentation.html

## G21. 회전 coupling·r/inertial 모드·CFS 진단

**선행:** G12, G13, G20 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** 느린 회전의 axial/polar 결합 고유문제를 풀고 r/inertial/gravito-inertial branch와 방사 성장률의 지원 범위를 명시한다.

**이론 산출물:** 회전차수별 coupled harmonic operator / corotating/inertial frequency 및 canonical-energy convention / zero-frequency subspace의 degenerate perturbation과 singular-limit 분석

**제안 파일 책임:**

- `docs/full_gr/theory/rotating_modes.md`
- `fortran_modes/src/perturbations/slow_rotation_blocks.f90`
- `python_frontend/tests/full_gr/test_inertial_modes.py`

**소비/생산 interface:**

- exports: `RotatingModeProblem(background_id,m,parity_family,l_truncation,rotation_order)`
- exports: `mode.frequency(frame="inertial"|"corotating")`
- exports: `mode.character -> harmonic_weights,canonical_energy,ancestor_ids`

**수용 조건:**

- **AC-G21-01 [NOT_RUN]** — Newtonian weak-field r-mode branch가 ω_co=−2mΩ/[l(l+1)]의 채택 컨벤션으로 수렴하고 m/Ω sign 변환이 일관된다.
- **AC-G21-02 [NOT_RUN]** — 동일 barotropic reference 모델에서 GR hybrid eigenfunctions와 frequency를 Lockitch et al.의 지정 표/모델과 비교하며 pure-axial ansatz로 강제하지 않는다.
- **AC-G21-03 [NOT_RUN]** — l truncation 및 Ω-order 증가에 대한 변화가 오차예산 이내이고, lowest-order singular operator의 격자의존 roots를 resolved discrete mode로 승인하지 않는다.
- **AC-G21-04 [NOT_RUN]** — CFS 후보의 inertial/corotating pattern speed, canonical-energy/flux sign 및 Imω를 구분 저장하며, 순성장률을 보고할 경우 독립 energy-flux 또는 outgoing 계산과 합의한다.

### G21 이론 연구 10단계

- [ ] **R1** m, equatorial/parity family, Ω expansion order, finite frequency window와 성장/감쇠 부호를 정의한다.
- [ ] **R2** Lockitch–Andersson–Friedman 및 nonbarotropic regularization 원전에서 barotropic hybrid와 singular slow-rotation 가정을 구별한다.
- [ ] **R3** 정적 axial zero subspace와 g-mode degeneracy를 출발점으로 쓰고 일반 GR barotrope에서 순수 r-mode eigenvector를 가정하지 않는다.
- [ ] **R4** coupled harmonic spectral method와 time evolution을 비교하여 주해법/독립 판독 역할을 정하고 단일 Kojima 방정식의 적용범위를 제한한다.
- [ ] **R5** 회전 섭동 연산자의 l↔l±1 및 요구 차수의 추가 coupling과 constraint를 유도하여 배경 order와 맞춘다.
- [ ] **R6** ω_co=ω−mΩ 및 weak-field r-branch 부호를 재유도하고 stationary mode와 rigid-rotation perturbation을 물리 진동과 구별한다.
- [ ] **R7** compactness와 Ω를 각각 줄이는 두 경로에서 frequency ratio와 harmonic weights가 어떻게 수렴하는지 계산한다.
- [ ] **R8** continuous/singular feature, numerical spurious root 및 unresolved damping을 별도 결과로 분류하고 frequency ordering만으로 branch를 교체하지 않는다.
- [ ] **R9** operator block, l cutoff, truncation evidence, frame metadata 및 canonical energy/flux 출력 계약을 고정한다.
- [ ] **R10** r/inertial fixture와 아직 미해결인 nonbarotropic singular 구간을 G23/G24에 그대로 인계한다.

### G21 코딩 연구 10단계

- [ ] **C1** G12/G13의 spherical fluid·spacetime 및 zero-mode 기록과 G20 배경 order를 확인한다.
- [ ] **C2** ell별 독립 solver 가정을 쓰는 코드를 찾아 coupled harmonic block에 필요한 sparse layout과 mode metadata를 분리한다.
- [ ] **C3** degenerate subspace initialization, sparse generalized/NEP solve 및 continuation을 선택하고 gauge/null vectors를 명시적으로 투영한다.
- [ ] **C4** 2개 compactness, 3개 spin, 3개 l cutoff의 제한된 acceptance matrix를 정하고 전체 Cartesian scan은 실행하지 않는다.
- [ ] **C5** axial/polar coupling blocks, regular-axis conditions, corotating transform, continuation weights와 energy diagnostics를 구현한다.
- [ ] **C6** m reversal, Ω=0 rank 변화, l cutoff 경계, duplicate eigenpairs, gauge nullspace 및 잘못된 spin-order 조합을 검사한다.
- [ ] **C7** Newtonian r-limit, GR barotrope reference 및 spherical ancestor recovery를 각각 독립 물리 검증으로 수행한다.
- [ ] **C8** radial grid/l cutoff/spin-order/외부 radiation error를 분리하고 매우 작은 Imω의 유효자리수를 추정한다.
- [ ] **C9** 원전 모델과 EOS/rotation/gauge가 일치하는지 및 CFS sign이 곧 measured growth로 오표기되지 않았는지 검토한다.
- [ ] **C10** 검증된 angular sectors·spin 구간·branch ancestry와 unresolved spectral pieces를 release registry에 기록한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_inertial_modes.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 지정 r/inertial branches와 finite 영역의 수용 여부가 결정되면 종료한다. singular truncation의 실패를 물리적 mode 부재로 해석하지 않으며 재유도 필요는 현 노드의 미해결 의무로 남긴다.

**원전/입력:**

- https://arxiv.org/abs/gr-qc/0008019
- https://arxiv.org/pdf/gr-qc/0210102
- https://arxiv.org/pdf/gr-qc/0106088

## G22. 빠른 회전 2D 정상 배경

**선행:** G02, G03, G20 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** R

**목표:** 비섭동적 회전 변형을 포함하는 stationary axisymmetric Einstein–fluid 배경과 독립 equilibrium adapter를 준비한다.

**이론 산출물:** 2D metric/first-integral 및 rotation-law 명세 / axis/equator/surface/asymptotic matching 조건 / ADM/Komar mass,J와 virial residual 정의

**제안 파일 책임:**

- `docs/full_gr/theory/axisymmetric_equilibrium.md`
- `fortran_modes/src/background/axisymmetric_equilibrium.f90`
- `python_frontend/compose_modes/background_adapters.py`
- `python_frontend/tests/full_gr/test_rotating_equilibrium.py`

**소비/생산 interface:**

- exports: `AxisymmetricBackground(eos_id,rotation_law,central_state,surface_shape,metric_gauge)`
- exports: `EquilibriumAdapter.load(source_manifest) -> immutable_fields`
- exports: `equilibrium.diagnostics -> mass_J_virial_constraint_residuals`

**수용 조건:**

- **AC-G22-01 [NOT_RUN]** — Ω→0에서 동일 EOS/central state의 TOV M,R,metric을 회수하고 작은 Ω에서 G20의 M/J/Q와 truncation 불확도 내 합의한다.
- **AC-G22-02 [NOT_RUN]** — 균일 회전 reference sequence의 M,J,equatorial/polar radii를 독립 RNS/LORENE 또는 동등한 equilibrium 결과와 비교한다.
- **AC-G22-03 [NOT_RUN]** — grid refinement에서 Einstein/virial residual과 surface shape가 수렴하고, mass-shedding 접근시 남는 오차를 명시한다.
- **AC-G22-04 [NOT_RUN]** — 선택한 differential j-law 입력을 지원할 때 rotation-law 및 integrability residual을 검사하며, 임의 Ω(r,θ) 배열을 자동 평형으로 승인하지 않는다.

### G22 이론 연구 10단계

- [ ] **R1** 2D 배경의 stationarity, axisymmetry, rotation law와 물질 class를 고정하고 좌표 radius와 circumferential radius를 구별한다.
- [ ] **R2** KEH/RNS의 원전 및 Hydro_RNSID 공식 문서를 읽어 EOS 형식, j-law, metric potential 및 단위를 대응시킨다.
- [ ] **R3** uniform/barotropic first-integral이 성립하는 조건과 baroclinic·magnetized 추가 방정식이 필요한 조건을 분리한다.
- [ ] **R4** 검증된 external equilibrium import와 native 2D solve를 비교하여 초기 production 경로를 결정하고 독립 구현을 검사자로 남긴다.
- [ ] **R5** 정상 Euler first integral, Einstein elliptic equations와 axis/surface/asymptotic 조건을 컨벤션에 맞게 정리한다.
- [ ] **R6** ADM/Komar mass와 angular momentum의 정의 및 slow-rotation J limit을 독립 유도하여 좌표 변환 오류를 검출한다.
- [ ] **R7** 구대칭·중간spin·mass-shedding 인접의 세 모델에서 interpolation residual과 native equilibrium residual을 분리 계산한다.
- [ ] **R8** 원자료 metric precision이 mode target보다 나쁘면 fine-grid interpolation만으로 개선되었다고 판단하지 않는다.
- [ ] **R9** surface-fitted coordinates, metric derivatives, matter gradients, rotation law, source version을 배경 API의 필수 입력으로 고정한다.
- [ ] **R10** G23용 native 2D grid와 independent adapter의 동일 물리 모델 identity를 보존하여 인계한다.

### G22 코딩 연구 10단계

- [ ] **C1** G02 EOS units와 G03/G20 sequence 정의를 읽고 rotating reference inputs를 고정한다.
- [ ] **C2** 1D radius-only consumers와 source hashes를 확인하고 2D metric/matter evaluator를 새 interface로 추가한다.
- [ ] **C3** spectral/multidomain 혹은 elliptic finite-difference 방법과 surface-fitted interpolation을 비교하여 하나의 실행 경로를 선택한다.
- [ ] **C4** uniform 3모델+differential 1모델, 각 3grid의 유한 fixture 예산을 잡고 background storage 크기를 측정한다.
- [ ] **C5** equilibrium ingestion/solve, unit conversion, surface reconstruction 및 metric derivative evaluator를 구현한다.
- [ ] **C6** 잘못된 radius definition, inconsistent Ω law, units, missing metric potential, interpolation outside domain을 실패시킨다.
- [ ] **C7** TOV/slow-rotation overlap과 independent rotating equilibrium의 M/J/surface를 비교한다.
- [ ] **C8** solver, interpolation, outer compactification 및 surface resolution의 영향별 오차표를 만든다.
- [ ] **C9** external code의 license/data provenance와 numerical convention이 comparison에 적합한지 bounded review한다.
- [ ] **C10** G23이 직접 읽을 immutable background packet과 허용 spin/rotation-law 도메인을 발행한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_rotating_equilibrium.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 지정 stationary background family와 adapter가 검증되면 종료한다. 임의 differential rotation 또는 thermal disequilibrium 평형의 미정성은 MODEL_UNDERSPECIFIED로 남긴다.

**원전/입력:**

- https://einsteintoolkit.org/thornguide/EinsteinInitialData/Hydro_RNSID/documentation.html
- https://github.com/cgca/rns/blob/main/source/rns.v2.0/manual.tex
- https://arxiv.org/pdf/2008.04127

## G23. 빠른 회전 full GR 2D spectrum과 독립 PDE 검산

**선행:** G04, G10, G11, G15, G21, G22 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** R

**목표:** stationary axisymmetric 별의 2D Einstein–fluid quadratic/nonlinear eigenproblem을 풀어 복소 spectrum을 탐색하고, 선형 time evolution으로 독립 검산한다.

**이론 산출물:** Lorenz-gauge second-order action과 2D Ritz–Galerkin QEP의 직접 유도 / 실제 회전별 외부 metric에서 outgoing/ECS 경계 및 analyticity 조건 / constraint/gauge nullspace와 physical finite eigenpairs의 분리 / independent IVP/response와 finite-domain spectrum 비교

**제안 파일 책임:**

- `docs/full_gr/theory/axisymmetric_spectral_problem.md`
- `fortran_modes/src/axisymmetric_action.f90`
- `fortran_modes/src/axisymmetric_spectral.f90`
- `fortran_modes/src/axisymmetric_gr_evolution.f90`
- `python_frontend/compose_modes/spectral_extraction.py`
- `python_frontend/tests/full_gr/test_axisymmetric_spectrum.py`

**소비/생산 interface:**

- exports: `assemble_axisymmetric_operator(background, perturbation, exterior_map) -> QEP_or_NEP`
- exports: `solve_spectrum(background, perturbation, spectral_domain, accuracy) -> SpectralResult`
- exports: `compute_response(background, source, boundary, frequency_domain) -> ResponseResult`
- exports: `extract_modes(time_response, window, observables) -> IndependentModeEvidence`

**수용 조건:**

- **AC-G23-01 [NOT_RUN]** — 동일 spherical input에서 G12/G13/G15의 fluid/spacetime eigenpairs를 회수하고 original-operator residual·Lorenz constraints·boundary residual을 함께 만족한다.
- **AC-G23-02 [NOT_RUN]** — 고정 rapid uniform-rotation 모델의 QEP/NEP eigenpairs가 radial/angular basis refinement와 ECS angle/start radius/outer-domain 변화에 안정적이며, 2020 IVP 또는 별도 evolution의 관측 가능한 frequencies와 합의한다.
- **AC-G23-03 [NOT_RUN]** — 회전별의 실제 외부 multipole metric을 사용하고 Schwarzschild/Kerr DtN을 무조건 재사용하지 않으며, 2026 preprint의 부족한 action/basis/gauge-filter details를 직접 유도·검증한 근거가 있다.
- **AC-G23-04 [NOT_RUN]** — 선택한 m=0,1,2 sectors·finite complex windows에서 물리 finite eigenpairs와 gauge/infinite/spurious eigenvalues를 분리하고, continuum/corotation 또는 조건 미확보 영역에서는 partial spectrum과 미해결 coverage를 반환한다.

### G23 이론 연구 10단계

- [ ] **R1** stationary axisymmetric 배경, exp(i m φ−iωt), finite m/complex windows와 spectral observable을 고정하고 IVP peak 검출만으로 일반 spectrum 목표를 충족시키지 않는다.
- [ ] **R2** Gao–Shibata 2611.03986v1의 action/QEP/ECS 명세와 Krüger–Kokkotas 2008.04127의 IVP 방정식을 읽어 서로 독립된 주해법·검산 역할로 배치한다.
- [ ] **R3** 새 preprint는 uniform zero-T perfect fluid 연구라는 전제를 보존하고 detailed formalism이 후속 논문 예정이므로 생략된 식을 검증된 코드처럼 사용하지 않는다.
- [ ] **R4** Lorenz-action Ritz–Galerkin QEP를 주경로로 제안하고 hyperboloidal/compactified 또는 검증된 exterior map을 ECS 대안으로 비교하되 한 실행경로를 선택한다.
- [ ] **R5** second-order Einstein–fluid action과 moving surface를 직접 변분하여 10 metric+3 displacement 및 gauge constraints를 얻고 우리 convention의 K0−ωK1+ω²K2를 조립하는 새 연구 의무를 수행한다.
- [ ] **R6** 원전 σ=−ω 변환과 outgoing exp(+iωr/c), ECS decay Im(ω exp(iϑ))>0를 검산하고 rotating-star exterior가 일반적으로 Schwarzschild/Kerr가 아님을 배경식에서 확인한다.
- [ ] **R7** 한 spherical 및 한 rapid model에서 basis order/ECS angle/start radius를 바꾸어 물리 poles와 rotating numerical continuum/gauge eigenvalues를 구별하는 계산을 한다.
- [ ] **R8** QEP finite eigenpair residual·gauge residual·eigenfunction character와 IVP evidence를 합쳐 판정하며 discretized matrix의 전체 eigenvalues를 continuum PDE 완비성으로 승격하지 않는다.
- [ ] **R9** operator rank,K2 singularity,external analytic continuation,frequency window와 coverage status를 SpectralResult 계약에 포함한다.
- [ ] **R10** G24에 QEP/NEP coefficients identity, basis/outer-map evidence, physical branch history와 IVP raw responses를 인계한다.

### G23 코딩 연구 10단계

- [ ] **C1** G15 evolution, G22 equilibrium과 G21 small-spin branches를 읽고 spherical input을 독립 회전검증의 기준으로 고정한다.
- [ ] **C2** 2D spectral matrix/operator assembly와 IVP field layout을 분리하고 metric-fluid coupling 및 moving-surface boundary blocks를 매핑한다.
- [ ] **C3** Ritz–Galerkin QEP를 singular-aware generalized eigenproblem 또는 matrix-free shift-invert/NEP로 풀고 원래 A(ω) residual로 검증한다; IVP는 독립 response check로 둔다.
- [ ] **C4** m=0,1,2의 선정 windows와 3basis levels,2ECS angles,2matching radii의 제한된 식별실험을 예산화하며 모든 조합을 무작정 실행하지 않는다.
- [ ] **C5** second-order action assembly,QEP/NEP solve,constraint/gauge projection,stellar multipole exterior ECS 및 IVP response를 구현한다.
- [ ] **C6** singular K2의 infinite eigenvalues,gauge modes,axis m=0/1 regularity,analytic-continuation domain errors와 dimension/unit mistakes를 검사한다.
- [ ] **C7** spherical limit,G21 slow rotation 및 BU IVP frequencies를 비교하고 2026 source-model raw inputs가 확보되면 해당 f/r/w branches를 별도 재현한다.
- [ ] **C8** basis truncation,ECS angle/radius,background continuation,outer boundary와 eigensolver conditioning을 분리하고 time-domain damping에는 observation/dissipation 오차를 추가한다.
- [ ] **C9** 구성한 QEP가 original constrained PDE와 일치하는지 및 최신 preprint의 미공개 세부를 임의 가정한 곳이 남는지 한 번 독립 검토한다.
- [ ] **C10** validated finite spectrum,partial/continuous regions,raw matrix/operator identities와 independent responses를 G24 release 입력으로 저장한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_axisymmetric_spectrum.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 선정 QEP/NEP 영역의 eigenpair validation과 독립 검산을 판정하면 종료한다. 생략된 action/외부 continuation을 닫지 못하면 spectral capability는 RESEARCH_ONLY/BLOCKED_DERIVATION이며 IVP frequency만으로 일반 spectrum 지원을 승인하지 않는다.

**원전/입력:**

- https://arxiv.org/html/2611.03986v1
- https://arxiv.org/pdf/2008.04127
- https://arxiv.org/abs/1910.08370

**원전의 제한:** ['2611.03986v1 was directly read via primary arXiv HTML/PDF extraction on 2026-12-01 KST; preprint, not independently reproduced here.', 'The cited preprint defers detailed formalism to a future paper. Basis choice, assembly details, gauge filtering and convergence tests remain implementation obligations.', 'Differential rotation is future work in the cited preprint; its scope is not evidence for arbitrary differential-rotation spectra.']

## G24. 회전 solver 독립 검증과 release

**선행:** G16, G17, G21, G23 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** R

**목표:** 느린/빠른 회전 경로의 겹침과 오차를 검증하고 실제 지원 spin·m·물질·관측량 범위를 release 계약으로 확정한다.

**이론 산출물:** 회전 approximation error와 PDE discretization error 비교 / canonical-energy/CFS neutral-point와 measured growth 구별 / rotation capability support matrix

**제안 파일 책임:**

- `docs/full_gr/validation/rotation_release.md`
- `specs/full_gr/rotation_cases.json`
- `artifacts/full_gr/G24/rotation_validation.json`
- `python_frontend/tests/full_gr/test_g24_acceptance.py`

**소비/생산 interface:**

- exports: `RotationValidationCase(background_id,operator_order,m,observables,reference_identity)`
- exports: `RotationCapability(spin_domain,m_sectors,frequency_error,damping_status)`

**수용 조건:**

- **AC-G24-01 [NOT_RUN]** — 같은 EOS/sequence에서 slow/rapid 경로의 Ω→0 및 작은 Ω overlap이 합성 오차예산 내 일치한다.
- **AC-G24-02 [NOT_RUN]** — 적어도 하나의 prograde/retrograde branch pair를 continuation으로 식별하고 zero-frequency/CFS neutral-point 부근에서 label과 frame 변환을 보존한다.
- **AC-G24-03 [NOT_RUN]** — 문헌 benchmark, self-convergence 및 독립 방법 결과의 provenance를 구분하고 상호 독립성이 없는 검증을 두 표로 중복 세지 않는다.
- **AC-G24-04 [NOT_RUN]** — advertised 각 spin/m/model 조합에 실수·허수 주파수의 별도 상태가 있으며 실패·미해결 조합은 release claims에서 제외된 채 machine-readable registry에 남는다.

### G24 이론 연구 10단계

- [ ] **R1** 이번 rotation release가 제공할 spin interval, m sectors, equilibrium family와 frequency/damping 관측량을 고정한다.
- [ ] **R2** G21/G23 원전의 input model와 수치 precision을 확인하고 literature figures의 digitization error를 기록한다.
- [ ] **R3** frame-dependence, near-neutral mode와 finite time resolution이 accuracy claim에 미치는 전제를 명시한다. fixed-J mass turning point와 dynamical quasiradial zero는 동일하다고 가정하지 않고 원전간 불일치가 있는 부호/순서 주장을 benchmark 진리값으로 고정하지 않는다.
- [ ] **R4** 동일 numerical kernel을 두 설정으로 돌리는 비교와 독립 solver 비교를 구별하여 evidence 우선순위를 정한다.
- [ ] **R5** slow/rapid difference를 spin truncation, background, PDE 및 extraction 오차의 합성으로 분해하는 비교식을 만든다.
- [ ] **R6** ω_inertial−mΩ=ω_corotating과 canonical-energy sign convention을 release 예제의 실제 단위로 검산한다.
- [ ] **R7** neutral point를 양쪽에서 접근하는 fixed spin bracket과 co-/counterrotating branch continuation을 계산한다.
- [ ] **R8** 검증 범위에서만 지원 판정하며 정밀한 frequency가 순성장률의 증거를 대신하지 않도록 claim를 판정한다. QEP finite-domain physical-pole 검증과 IVP observable 검증을 별도 capability로 남긴다.
- [ ] **R9** acceptance matrix에 각 observable의 reference, uncertainty, resolved/unresolved 및 physical branch identity를 결합한다.
- [ ] **R10** G30이 재사용할 회전 검증 근거와 남은 corotation/growth 한계를 immutable release record로 인계한다.

### G24 코딩 연구 10단계

- [ ] **C1** G16/G17 검증 정책과 G21/G23 raw evidence를 읽고 추가 실행이 필요한 changed dependencies만 정한다.
- [ ] **C2** 서로 다른 결과 schema에서 frame, units, model identity를 canonical comparison row로 매핑한다.
- [ ] **C3** branch-aware comparator와 component-wise uncertainty 판정을 구현하고 sorted-frequency-only matching을 금지한다.
- [ ] **C4** 기존 3개 reference와 1개 neutral-point bracket의 재사용/추가 비용을 사전에 정한다.
- [ ] **C5** rotation case manifest, comparison report, support registry 및 install/reproduce entry point를 작성한다.
- [ ] **C6** 잘못된 frame sign, 다른 EOS로의 비교, missing Imω uncertainty, duplicated evidence를 rejection fixture로 검사한다.
- [ ] **C7** slow/rapid overlap, spherical ancestor 및 문헌 reference를 실제 명령으로 검증한다. QEP와 IVP agreement는 실제 excitation된 observables의 범위에서만 기록한다.
- [ ] **C8** spin interpolation과 neutral bracket width를 error에 더하고 reference resolution 이상의 자릿수를 주장하지 않는다.
- [ ] **C9** 한 reviewer가 raw observables와 source identities로 advertised rotation claims를 대조한다.
- [ ] **C10** rotation release의 supported/experimental/unsupported 범위, 실패 기록, 재현명령을 저장하고 다음 노드에 넘긴다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_g24_acceptance.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** rotation claim별 판정과 재현 기록이 완성되면 종료한다. validation 절차를 새 연구노드로 무한 분기하지 않으며 해결되지 않은 growth/corotation은 그대로 남긴다.

**원전/입력:**

- https://arxiv.org/pdf/2008.04127
- https://arxiv.org/pdf/gr-qc/0210102
- https://arxiv.org/html/2611.03986v1

## G25. 상대론적 탄성 crust와 전단 모드

**선행:** G02, G04, G09, G12 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** elastic stress와 시공간 섭동을 결합하여 axial torsional 및 polar shear/interface 모드를 계산한다.

**이론 산출물:** 상대론적 material strain/traction와 선형 stress 유도 / fluid-solid 및 solid-vacuum matching / shear/longitudinal characteristic speeds와 zero-shear limit

**제안 파일 책임:**

- `docs/full_gr/theory/elastic_crust.md`
- `fortran_modes/src/matter/elasticity.f90`
- `fortran_modes/src/perturbations/elastic_blocks.f90`
- `python_frontend/tests/full_gr/test_elastic_modes.py`

**소비/생산 interface:**

- exports: `ElasticMaterial(eos_id,shear_modulus,material_metric,prestress,slip_policy)`
- exports: `elastic.traction(perturbed_surface_normal,eigenfield)`
- exports: `ElasticModeCharacter(shear_energy,fluid_energy,metric_energy)`

**수용 조건:**

- **AC-G25-01 [NOT_RUN]** — μ→0에서 matched fluid/fullGR operator와 spectrum을 회수하고 임의의 ghost traction constraints가 남지 않는다.
- **AC-G25-02 [NOT_RUN]** — isotropic local medium에서 c_T²=μc²/(ε+p)의 shear-wave limit과 traction-free thin-shell torsional limit을 확인한다.
- **AC-G25-03 [NOT_RUN]** — Samuelsson–Andersson의 정확히 복원한 background/material model에서 Table 4 real t-mode frequencies와 Table 2/3 w-mode subset을 비교한다.
- **AC-G25-04 [NOT_RUN]** — crust-core/surface traction jump와 slip 조건이 만족되고 Imω가 수치 바닥 아래면 DAMPING_UNRESOLVED 또는 불확도에 근거한 bound를 반환한다.

### G25 이론 연구 10단계

- [ ] **R1** axial torsional와 polar spheroidal sector, isotropic elasticity 및 strain-free/prestrained 배경 선택을 정의한다.
- [ ] **R2** fullGR axial elastic/superfluid 원전과 relativistic Lagrangian elasticity 원전의 material 변수와 traction 정의를 확보한다.
- [ ] **R3** crust μ(r), composition, core slip/no-slip 및 background prestress의 필요한 입력을 명시한다.
- [ ] **R4** Eulerian stress 변수와 Lagrangian material-displacement 변수 formulation을 비교하고 움직이는 계면을 일관되게 다루는 것을 선택한다.
- [ ] **R5** elastic stress variation, metric-induced strain 및 perturbed normal을 포함한 traction boundary conditions를 유도한다.
- [ ] **R6** local shear-wave dispersion와 μ→0 fluid limit, rigid rotation zero mode를 독립 검산한다.
- [ ] **R7** crust thickness와 μ amplitude를 각각 바꾸는 fixed model에서 t-mode scaling 및 fluid/shear avoided crossing을 계산한다.
- [ ] **R8** fluid node count 대신 shear-energy localization과 continuation으로 t/shear label을 판정하고 tiny Imω를 0으로 둔갑시키지 않는다.
- [ ] **R9** material identity, strain convention, traction residual 및 damping-resolved flag를 output 계약에 넣는다.
- [ ] **R10** G27/G29용 elastic operator, boundary conditions와 validated material range를 인계한다.

### G25 코딩 연구 10단계

- [ ] **C1** G09 surface/interface transfer와 G12 fluid sector의 계약을 읽고 elastic-free baseline을 보존한다.
- [ ] **C2** stress/current interface에 elastic dofs를 추가할 위치와 axial/polar solver에서 실제 사용하는 coefficients를 매핑한다.
- [ ] **C3** fluid-solid multidomain integration 또는 spectral blocks를 선택하고 traction과 displacement의 독립 rank를 보장한다.
- [ ] **C4** μ=0, thin-shell, reference crust 2개와 3grid refinement의 고정 예산을 정한다.
- [ ] **C5** elastic constitutive law, solid eigenfield, traction matching, shear-energy diagnostics를 구현한다.
- [ ] **C6** negative μ, missing material profile, incorrect slip policy, vanishing crust thickness와 μ→0 rank change를 검사한다.
- [ ] **C7** local shear dispersion, thin shell, reference t/w results 및 fullGR-fluid recovery를 검증한다.
- [ ] **C8** crust resolution, interface position, strain normalization과 tiny Imω의 cancellation error를 분리 측정한다.
- [ ] **C9** Cowling torsional agreement를 fullGR damping evidence로 잘못 사용하는지와 material input의 일관성을 검토한다.
- [ ] **C10** 검증된 elastic cases와 real/imag frequency 상태를 보존하고 magnetic/superfluid 조합의 입력 계약을 발행한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_elastic_modes.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 축/극 탄성 sector의 정해진 benchmarks와 boundary contracts가 판정되면 종료한다. 직접 damping 결정 실패는 real frequency 실패와 구별하며 arbitrary-precision 확장은 필요성에 따라 현 노드 안에서 결정한다.

**원전/입력:**

- https://arxiv.org/pdf/0903.2437
- https://arxiv.org/abs/1811.09419v2

## G26. 초유체 다중 current와 counter-moving 모드

**선행:** G02, G04, G09, G12 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** entrainment를 포함한 일관된 two-fluid GR 섭동과 ordinary/counter-moving branches를 구현한다.

**이론 산출물:** variational multi-current equations 및 stress/chemical momenta / superfluid-normal interface와 shrinking-superfluid-region limit / entrainment admissibility와 mode-character 정의

**제안 파일 책임:**

- `docs/full_gr/theory/superfluid_modes.md`
- `fortran_modes/src/matter/multifluid.f90`
- `fortran_modes/src/perturbations/superfluid_blocks.f90`
- `python_frontend/tests/full_gr/test_superfluid_modes.py`

**소비/생산 interface:**

- exports: `MultiFluidEOS(master_function,chemical_derivatives,entrainment,critical_temperatures)`
- exports: `SuperfluidRegionMap(background_id,temperature_profile)`
- exports: `mode.character -> co_motion,counter_motion,energy_partition,ancestor_ids`

**수용 조건:**

- **AC-G26-01 [NOT_RUN]** — one-fluid locked-current 및 decoupled limits를 각각 재현하며 두 극한을 서로 같은 것으로 처리하지 않는다.
- **AC-G26-02 [NOT_RUN]** — Gualtieri et al. model A Table I의 온도 3개·sf0–sf2를 원전 단위 c/(2πR)로 복원하고 fixed interpolation error budget 내 비교한다.
- **AC-G26-03 [NOT_RUN]** — normal-superfluid 경계에서 current/traction/metric matching이 성립하고 superfluid region 소멸에 따라 dof/rank가 물리적으로 감소한다.
- **AC-G26-04 [NOT_RUN]** — avoided crossing을 지나 eigenfield energy partition과 branch identity를 추적하며 entrainment matrix의 thermodynamic/causal admissibility를 만족한다.

### G26 이론 연구 10단계

- [ ] **R1** 독립 currents, chemical composition, thermal normal component 및 electromagnetic locking의 모델을 정의한다.
- [ ] **R2** Gualtieri et al.의 fully coupled finite-T QNM 식과 decoupled benchmark가 쓰는 EOS/entrainment/temperature profile을 고정한다.
- [ ] **R3** single EOS p(ε)만으로 부족한 entrainment와 chemical derivatives, critical-temperature inputs를 선언한다.
- [ ] **R4** master-function formulation과 온도의존 hydrodynamic matrix formulation을 비교해 변환을 정의하고 동일 모델에서 검증한다.
- [ ] **R5** current conservation, Euler/potentiality equations와 metric perturbation을 함께 선형화하여 independent dof 및 interface equations를 도출한다.
- [ ] **R6** locked-current one-fluid limit, weak-coupling decoupled limit 및 local two-sound dispersion를 독립 계산한다.
- [ ] **R7** temperature 또는 coupling parameter를 지나 ordinary/counter-moving avoided crossing을 지나는 짧은 continuation을 계산한다.
- [ ] **R8** 단일 radial node count를 보편 index로 쓰지 않고 energy partition·continuation·symmetry로 label을 판정한다.
- [ ] **R9** entrainment source identity, current normalization, region map와 coupling status를 native interface/결과에 바인딩한다.
- [ ] **R10** G28의 thermal closure와 G29 elastic-superfluid 조합에 필요한 current/stress map을 근거와 함께 인계한다.

### G26 코딩 연구 10단계

- [ ] **C1** G02 thermodynamics와 G09 fluid interface 증거를 확인하고 one-fluid reference eigenfields를 고정한다.
- [ ] **C2** 물질 dof가 하나라는 solver 가정을 찾아 multifluid blocks, variable-rank domains와 data schema를 설계한다.
- [ ] **C3** coupled complex BVP를 주해법으로 선택하고 decoupled solver는 limit check용으로만 둔다.
- [ ] **C4** Table I의 9개 frequencies, one-fluid limit 및 1개 avoided-crossing strip의 고정 계산량을 예산화한다.
- [ ] **C5** entrainment/chemical matrices, relative-current variables, region matching 및 energy diagnostics를 구현한다.
- [ ] **C6** nonpositive kinetic matrix, missing derivatives, disappearing region, current locking과 dimensional mismatch를 검사한다.
- [ ] **C7** reference dimensionless sf modes, decoupled limit와 one-fluid GR spectrum을 각각 비교한다.
- [ ] **C8** entrainment interpolation, region boundary, near-crossing spacing과 root conditioning을 변화시켜 오차를 측정한다.
- [ ] **C9** 같은 label이 crossing에서 물리 character를 바꾸는지와 source data를 임의 생성한 부분이 없는지 검토한다.
- [ ] **C10** superfluid capability와 unresolved input models, raw profiles, continuation graph를 저장한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_superfluid_modes.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 고정 multi-current 물질 모델과 reference branches가 판정되면 종료한다. entrainment/critical-T가 없는 EOS 요청은 BLOCKED_MODEL_INPUT이며 임의 기본값으로 production claim를 만들지 않는다.

**원전/입력:**

- https://arxiv.org/pdf/1404.7512
- https://arxiv.org/pdf/1105.4040
- https://arxiv.org/abs/1811.09419v2

## G27. 자기 평형·full GR magnetoelastic spectrum

**선행:** G22, G23, G25 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** M

**목표:** 일관된 자기 2D 배경에서 Einstein–Maxwell–matter를 결합하고 discrete modes와 Alfvén continuum 응답을 모두 표현한다.

**이론 산출물:** magnetic equilibrium/current-law 및 total stress / linear Einstein–Maxwell–elastic operator와 EM/traction boundary / Alfvén continuum·phase mixing·isolated poles의 판별 기준

**제안 파일 책임:**

- `docs/full_gr/theory/magnetoelastic_gr.md`
- `fortran_modes/src/background/magnetic_equilibrium.f90`
- `fortran_modes/src/matter/grmhd_elastic.f90`
- `python_frontend/compose_modes/continuum_analysis.py`
- `python_frontend/tests/full_gr/test_magnetoelastic_modes.py`

**소비/생산 interface:**

- exports: `MagneticModel(topology,current_law,conductivity,exterior_model,superconductivity_model)`
- exports: `MagnetoelasticProblem(background_id,m,elastic_id,metric_dynamics=True)`
- exports: `SpectrumResponse(poles,continuum_bands,edges,turning_points,time_response)`

**수용 조건:**

- **AC-G27-01 [NOT_RUN]** — magnetic background가 Einstein–Maxwell–Euler/total-stress equilibrium 및 divB constraints를 만족하며 B→0에서 G22 배경을 회수한다.
- **AC-G27-02 [NOT_RUN]** — B→0과 μ→0의 각각 다른 극한에서 elastic/fullGR fluid·magnetic 결과를 회수하고 uniform local medium의 Alfvén dispersion을 확인한다.
- **AC-G27-03 [NOT_RUN]** — 선택된 field-line continuum test에서 continuum interval/edge의 resolution convergence를 보이고 격자 의존 dense eigenvalues를 isolated modes로 등록하지 않는다.
- **AC-G27-04 [NOT_RUN]** — fullGR magnetoelastic case에 independent constraint/energy-flux 검사와 refinement evidence가 있으며 Gabler Cowling 결과는 approximation-specific benchmark로만 사용한다.

### G27 이론 연구 10단계

- [ ] **R1** normal-conducting ideal MHD를 시작 모델로 고정하고 field topology, rotation, crust 및 exterior electrovac/force-free 선택을 명시한다. 첫 fullGR benchmark는 명시적인 electrovac exterior로 고정할 수 있으며 arbitrary force-free/flux-tube 이론을 자동 지원으로 약속하지 않는다.
- [ ] **R2** Gabler magnetoelastic 원전의 Cowling·near-spherical 가정과 fullGR elastic/Einstein–Maxwell 이론을 구별하여 source map을 만든다.
- [ ] **R3** background magnetic deformation, current law와 conductivity를 metric perturbation만 추가해서 대체할 수 없음을 물리 전제로 기록한다.
- [ ] **R4** field-line continuum approximation, multidimensional frequency domain와 time-domain response를 비교하여 문제 종류별 역할을 결정한다.
- [ ] **R5** total fluid+EM+elastic stress 및 Maxwell equations를 같은 배경에서 선형화하고 surface/core traction와 EM junction 조건을 유도한다.
- [ ] **R6** comoving magnetic energy b²=B²/μ0 정의하에서 v_A²=c²b²/(ε+p+b²)의 local limit와 B→0/μ→0를 검산한다.
- [ ] **R7** poloidal reference에서 field-line travel-time continuum와 2D evolution의 edges/turning-point QPO를 비교하는 계산을 설계한다.
- [ ] **R8** discrete pole, continuum, phase-mixing transient, numerical diffusion을 분류하고 QPO peak를 자동 normal mode로 승격하지 않는다.
- [ ] **R9** magnetic equilibrium identity, constitutive/exterior law, spectrum_type 및 continuum diagnostics를 API 필드로 고정한다.
- [ ] **R10** G29에 검증된 topology/field-strength/물질 조합과 아직 미정인 superconducting/vortex coupling을 인계한다.

### G27 코딩 연구 10단계

- [ ] **C1** G22 axisymmetric equilibrium, G23 metric PDE와 G25 traction interface의 실제 계약을 재사용한다.
- [ ] **C2** magnetic divergence, induction variables, total stress와 continuum output을 기존 mode-only schema에 추가할 위치를 정한다.
- [ ] **C3** G23의 constrained spectral operator를 물질+EM로 확장해 isolated pole 주경로로 쓰고, constraint-preserving time response/field-line analysis로 continuum을 판독한다; 모든 continuum을 discrete QEP로 바꾸지 않는다.
- [ ] **C4** B=0,μ=0,local-wave,1개 poloidal continuum,1개 fullGR magnetoelastic fixture의 고정 실행행렬을 둔다.
- [ ] **C5** magnetic equilibrium solver/adapter, perturbed induction+Einstein+elastic coupling, EM boundaries와 response diagnostics를 구현한다. isolated sector에는 spectral assembly를 제공하고 continuum/phase-mixing은 compute_response 결과로 보존한다.
- [ ] **C6** divB violation, inconsistent current law, missing exterior condition, negative magnetic energy와 invalid superconducting flag를 거부한다.
- [ ] **C7** Alfvén dispersion와 limiting reductions, known Cowling response 및 fullGR energy/constraints를 각각 비교한다.
- [ ] **C8** field-line/angular resolution, boundary leakage, numerical resistivity와 magnetic background error를 분리해 continuum/pole uncertainty를 측정한다.
- [ ] **C9** 자기장 모델·근사차수·continuum classification이 실제 구현과 일치하는지 한 번 독립 검토한다.
- [ ] **C10** 지원되는 magnetic models와 spectrum response 유형, unresolved branches 및 재현 가능한 field topology를 저장한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_magnetoelastic_modes.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 고정 magnetic model과 continuum/pole 구분의 검증이 끝나면 종료한다. superconductivity·force-free exterior 등의 미정 구성식을 허위 구현으로 채우지 않고 model dependency로 남긴다.

**원전/입력:**

- https://arxiv.org/pdf/1109.6233
- https://arxiv.org/abs/1208.6443
- https://arxiv.org/pdf/0903.2437

## G28. 유한 온도·반응·상전환률·인과적 소산

**선행:** G02, G04, G09, G26 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** S

**목표:** 온도·조성 relaxation, finite conversion kinetics와 causal transport를 포함하는 복소 mode 문제를 정의하고 계산한다.

**이론 산출물:** finite-T thermodynamics와 frequency-dependent closure / interface conversion kinetics 및 dissipative matching / causality/entropy production과 thermal/viscous branches

**제안 파일 책임:**

- `docs/full_gr/theory/dissipative_modes.md`
- `fortran_modes/src/matter/reaction_transport.f90`
- `fortran_modes/src/interfaces/conversion_kinetics.f90`
- `python_frontend/tests/full_gr/test_dissipative_modes.py`

**소비/생산 interface:**

- exports: `ThermalReactionModel(eos_id,entropy_or_T,composition,reaction_matrix,transport_closure)`
- exports: `ConversionLaw(flux_affinity_relation,phase_thermodynamics)`
- exports: `MaterialResponse(omega_local) -> complex_coefficients,pole_metadata`

**수용 조건:**

- **AC-G28-01 [NOT_RUN]** — frozen reaction, instantaneous equilibration 및 zero transport limit에서 해당 conservative fullGR 문제를 회수하고 local dispersion의 causality/stability 조건을 검사한다.
- **AC-G28-02 [NOT_RUN]** — finite conversion law의 zero/infinite-rate limits가 G09 slow/rapid interface conditions와 일치하며 finite rate에서 물리 flux/traction balance와 nonnegative dissipative work가 성립한다.
- **AC-G28-03 [NOT_RUN]** — 선택한 reaction g-mode benchmark에서 complex frequency와 overdamped transition을 continuation으로 재현하며 원전의 fullGR 비교구간과 Cowling survey를 구별한다.
- **AC-G28-04 [NOT_RUN]** — relaxation/viscous material poles와 stellar QNM을 구별하고 Imω가 추정 오차보다 충분히 클 때만 finite damping/growth time을 확정한다.

### G28 이론 연구 10단계

- [ ] **R1** temperature/entropy profile, species, chemical imbalance, interface rate와 transport model을 고정하고 배경 정지근사의 timescale 조건을 선언한다.
- [ ] **R2** Zhao et al.의 complex dynamical sound speed와 Redondo–Yuste BDNK radiative perturbation 원전을 모델별 근거로 읽는다.
- [ ] **R3** 배경 beta equilibrium과 섭동 frozen composition의 차이 및 finite-T entrainment 변화를 독립 입력으로 명시한다.
- [ ] **R4** weak-damping energy correction, frequency-dependent NEP와 causal time-domain transport를 비교하고 각 적용 구간을 정한다.
- [ ] **R5** reaction equations와 thermodynamic Jacobian에서 complex response를 유도하고 proper local ω와 asymptotic coordinate ω의 redshift를 반영한다.
- [ ] **R6** single-relaxation toy model의 response denominator 1−iωτ, frozen/equilibrated limits와 entropy-production sign을 독립 검산한다.
- [ ] **R7** ωτ가 작은/중간/큰 fixed cases와 finite conversion coefficient 0/중간/큰값에서 branch 이동·overdamping을 계산한다.
- [ ] **R8** closure poles, new relaxation modes, QNM damping과 instability를 구별하고 강한 소산에서 단순 1/τ 합산을 사용하지 않는다.
- [ ] **R9** transport closure/version, reaction coefficients, local time convention, material pole map와 interface rate를 operator identity로 고정한다.
- [ ] **R10** G29의 superfluid/thermal/phase-transition 조합을 위한 구성식·admissible parameter domain과 미해결 transport 가정을 인계한다.

### G28 코딩 연구 10단계

- [ ] **C1** G02 EOS derivatives, G09 kinetic-free interfaces와 G26 entrainment/temperature 계약을 확인한다.
- [ ] **C2** real barotrope coefficients를 가정하는 위치를 찾아 complex frequency-dependent material response 및 domain poles를 노출한다.
- [ ] **C3** NEP root/contour method와 causal evolution solver 중 물질모델에 맞는 주경로를 선택하고 analytic material poles를 explicit 처리한다.
- [ ] **C4** reaction 3regimes,conversion 3regimes,1개 causal-viscous dispersion와 literature strip의 유한 실행예산을 정한다.
- [ ] **C5** reaction/transport matrices, conversion flux law, complex derivatives 및 overdamped/relaxation branch output을 구현한다.
- [ ] **C6** negative relaxation time, acausal parameters, EOS derivative mismatch, insufficient chemical input과 material-pole crossing을 검사한다.
- [ ] **C7** frozen/fast/zero-dissipation limits와 local dispersion, selected fullGR reaction benchmark를 비교한다.
- [ ] **C8** stiff relaxation, near-zero real part, weak Imω, interface coefficient와 thermodynamic interpolation 오차를 분리한다.
- [ ] **C9** BDNK/다른 transport theory의 가정이 실제 coefficients에 적용되는지와 damping evidence의 범위를 검토한다.
- [ ] **C10** 지원 모델·rate range·damping resolution 및 source microphysics identity를 저장하고 G29에 인계한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_dissipative_modes.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 명시한 finite-T/kinetics/transport 모델과 고정 rates 영역을 판정하면 종료한다. EOS/반응률/finite-conversion law가 없으면 BLOCKED_MODEL_INPUT이며 임의 문헌값 혼합으로 보완하지 않는다.

**원전/입력:**

- https://arxiv.org/pdf/2504.12230
- https://arxiv.org/pdf/2411.16841v2
- https://arxiv.org/pdf/1404.7512

## G29. 고정 multiphysics 조합행렬과 호환성

**선행:** G21, G23, G25, G26, G27, G28 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** M

**목표:** 개별 module 통과를 조합 통과로 간주하지 않고 물질·배경·경계·스펙트럼이 일관된 지원 조합을 고정한다.

**이론 산출물:** 조합별 independent dof/total stress/current/closure map / cross terms 및 interface compatibility 유도 / support-state와 reduction graph

**제안 파일 책임:**

- `specs/full_gr/physics_combinations.json`
- `docs/full_gr/theory/combined_models.md`
- `python_frontend/compose_modes/model_dispatch.py`
- `python_frontend/tests/full_gr/test_physics_combinations.py`

**소비/생산 interface:**

- exports: `PhysicsCombination(background,rotation,elasticity,superfluidity,magnetic,thermal,interface_model)`
- exports: `resolve_combination -> operator_id|required_missing_inputs|unsupported_reason`
- exports: `CombinedModelReduction(child_model,parent_limit,expected_observables)`

**수용 조건:**

- **AC-G29-01 [NOT_RUN]** — 고정 조합행렬의 각 advertised row에 물질 구성식, 배경, gauge, boundary와 independent degrees of freedom이 명시되고 누락 입력이 실행 전에 거부된다.
- **AC-G29-02 [NOT_RUN]** — elastic+superfluid,magnetic+elastic,superfluid+thermal 및 rotating+stratified 최소 조합의 total stress/current와 limiting reductions가 성립한다.
- **AC-G29-03 [NOT_RUN]** — 각 구현 조합에 적어도 하나의 independent physical check와 changed cross-term test가 있고 개별 module 결과만 복사한 행은 통과하지 않는다.
- **AC-G29-04 [NOT_RUN]** — 검증하지 않은 rapid-rotation+magnetic+superfluid+elastic+thermal 전체 조합을 자동 활성화하지 않으며 unsupported/research-only 상태와 다음 최소 model input을 기계적으로 반환한다.

### G29 이론 연구 10단계

- [ ] **R1** 지원 행을 먼저 유한 목록으로 고정하고 일반 physics flag의 모든 Cartesian 조합이 지원된다는 해석을 배제한다.
- [ ] **R2** 각 mixed row의 원전 또는 직접 유도 근거를 연결하며 elastic-superfluid의 action-level theory와 numerical reference를 구별한다.
- [ ] **R3** 공유 species/current, electromagnetic locking, vortex/flux-tube pinning과 mutual-friction 입력이 필요한 행을 식별한다.
- [ ] **R4** 모듈 stress를 단순 합산하는 방법과 공통 action/closure에서 재선형화하는 방법을 비교해 cross terms를 보존하는 방식을 선택한다.
- [ ] **R5** 각 조합의 total stress/current와 traction/chemical/EM junction을 다시 유도하고 같은 dof를 중복 계수하지 않는다.
- [ ] **R6** 한 coupling씩 0으로 보내는 reduction graph의 두 다른 경로가 같은 parent limit로 가는지 독립 확인한다.
- [ ] **R7** elastic-superfluid와 rotating-stratified의 avoided crossing, magnetic-elastic의 continuum 변화를 fixed mixed fixture에서 계산한다.
- [ ] **R8** 조합 이론의 부재, 미구현, 수치 실패 및 input 부족을 구별하고 한 행의 실패를 모든 mixed physics에 대한 no-go로 확대하지 않는다.
- [ ] **R9** CombinationContract에 constitutive identity,cross_term_version,required_inputs,operator_rank 및 validation_scope를 필수화한다.
- [ ] **R10** G30에 지원 행·차단 행·근거와 조합별 benchmark를 넘기고 새로운 행을 자동 추가하지 않는다.

### G29 코딩 연구 10단계

- [ ] **C1** G21/G23/G25–G28의 support registry와 operator identities를 읽고 현재 구현 가능한 조합을 확인한다.
- [ ] **C2** 각 모듈의 current/stress ownership과 boundary contributions를 표로 만들어 중복 coupling을 방지한다.
- [ ] **C3** declarative compatibility resolver와 explicit operator composition을 사용하고 unsupported fallback을 금지한다.
- [ ] **C4** 고정 행별 대표 1–2fixture와 필요한 limit tests만 예산화하고 전체 parameter product를 피한다.
- [ ] **C5** physics combination manifest, input dependency resolver, cross-term assembly와 support-state errors를 구현한다.
- [ ] **C6** 모든 미지원 조합, 누락 entrainment/rate/exterior law와 inconsistent background를 table-driven negative tests로 검사한다.
- [ ] **C7** mixed fixture의 conservation/energy와 양방향 limit-reduction을 실행한다.
- [ ] **C8** 조합 고유의 stiffness·near-degeneracy·interface conditioning을 측정하고 단일모듈 error budget을 무비판적으로 재사용하지 않는다.
- [ ] **C9** 한 reviewer가 조합행렬과 actual dispatch를 대조하여 unsupported silent fallback과 untested cross terms를 찾는다.
- [ ] **C10** fixed combination manifest와 근거 상태를 저장하고 G30으로 인계한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_physics_combinations.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 고정 행의 지원/미지원/차단 판정과 최소 입력이 명확하면 종료한다. full Cartesian support를 완료조건으로 삼지 않되 사용자가 지정한 mixed row는 빠뜨리지 않고 blocked 의무로 남긴다.

**원전/입력:**

- https://arxiv.org/abs/1811.09419v2
- https://arxiv.org/pdf/0903.2437
- https://arxiv.org/pdf/1404.7512
- https://arxiv.org/pdf/1109.6233

## G30. Multiphysics 독립 검증과 지원범위 인증

**선행:** G14, G16, G24, G29 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** M

**목표:** 고정 물질 조합별 spectrum·constraints·error budget를 독립 검증하고 공개 가능한 과학적 지원 명세를 확정한다.

**이론 산출물:** mixed-model validation evidence map / observable별 error/identity 및 finite-domain coverage / production/research-only capability ledger

**제안 파일 책임:**

- `docs/full_gr/validation/multiphysics_validation.md`
- `specs/full_gr/multiphysics_cases.json`
- `artifacts/full_gr/G30/validation_matrix.json`
- `python_frontend/tests/full_gr/test_multiphysics_release_claims.py`

**소비/생산 interface:**

- exports: `ValidationEvidence(model_id,spectral_type,observable,method,reference,uncertainty,scope)`
- exports: `CapabilityClaim(physics_combination,parameter_domain,spectral_domain,observable_status)`
- exports: `release.resolve_claim -> supported|experimental|blocked`

**수용 조건:**

- **AC-G30-01 [NOT_RUN]** — advertised 각 조합에 source-locked input, 원식-to-code traceability, actual run evidence와 independent comparison가 연결되고 NOT_RUN은 통과로 집계되지 않는다.
- **AC-G30-02 [NOT_RUN]** — discrete QNM,normal mode,zero mode,continuum response를 구별한 benchmark가 있으며 spectrum coverage claim이 G11의 analytic/finite-domain 조건을 만족한다.
- **AC-G30-03 [NOT_RUN]** — real/imag frequency 및 eigenfield/interface/constraint 오차예산을 model별로 제시하고 damping underresolution과 missing mode identity를 별도 상태로 보존한다.
- **AC-G30-04 [NOT_RUN]** — fresh installation/restart에서 mixed-model evidence를 재현하고 branch/model/input 오류를 검사하며 지원범위를 넘는 요청은 정확한 unsupported/blocker를 반환한다.

### G30 이론 연구 10단계

- [ ] **R1** 최종 multiphysics release가 주장할 고정 model rows,parameter boxes,mode families와 관측량을 정의한다.
- [ ] **R2** 문헌 benchmark의 approximation, source version, uncertainty와 독립성 수준을 원전별로 검토한다.
- [ ] **R3** 선형·stationary·closure assumptions와 continuum/weak damping의 식별 제한을 각 claim에 붙인다.
- [ ] **R4** independent frequency-domain,time-domain,local dispersion 및 nonlinear small-amplitude reference 중 claim별로 맞는 비교를 선택한다.
- [ ] **R5** 각 claim의 오류를 background/material/interpolation/operator/boundary/extraction로 분해하고 누락항을 unresolved로 남긴다.
- [ ] **R6** 선행 approximation을 줄이는 limit와 conserved flux/constraint의 independent checks가 모두 같은 물리 모델인지 확인한다.
- [ ] **R7** 가장 오차가 큰 mixed fixture 하나와 가장 약한 damping fixture 하나에서 판별력 있는 refinement를 수행하도록 계획한다.
- [ ] **R8** 통과한 세부 claim만 supported로 확정하며 partial implementation을 모든 mode/all physics 지원으로 승격하지 않는다.
- [ ] **R9** release schema에 observable status와 model/spectral domain을 필수화하고 unsupported response도 reproducible artifact로 둔다.
- [ ] **R10** G31 최종 release에 validated claims,remaining obligations와 source evidence를 전달한다.

### G30 코딩 연구 10단계

- [ ] **C1** G14/G16/G24/G29의 검증 근거를 재사용하고 changed dependencies 또는 누락 비교만 추가 실행으로 정한다.
- [ ] **C2** physics combination registry와 install/restart API가 동일 model identity를 사용하는지 대응표를 만든다.
- [ ] **C3** claim-aware comparator와 deterministic replay를 사용하되 byte identity와 scientific tolerance를 별도 판정한다.
- [ ] **C4** 대표 mixed fixture의 fresh-install 실행과 핵심 error-risk refinement만 고정하여 검증 비용의 무한 증식을 막는다.
- [ ] **C5** validation matrix, source manifests, known-limit report와 release claim resolver를 구현한다.
- [ ] **C6** NOT_RUN evidence,wrong model,missing damping uncertainty,continuum-as-discrete 및 stale dependency를 rejection tests로 검사한다.
- [ ] **C7** mixed-model limiting cases,independent literature/model references 및 physics constraints를 실제 명령으로 검증한다.
- [ ] **C8** 가장 취약한 관측량의 error budget를 재계산하여 declared tolerance와 실제 available precision을 비교한다.
- [ ] **C9** 독립 검토자는 raw artifacts와 claim 목록만으로 한 번 수용 여부를 판단하고 새 reviewer chain을 생성하지 않는다.
- [ ] **C10** 최종 지원행렬·실패분류·재현명령·정확한 source SHA를 저장하여 G31 패키징의 입력으로 고정한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_multiphysics_release_claims.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** 고정 claim 목록이 evidence-backed supported/experimental/blocked로 판정되면 검증을 종료한다. 미해결 이론·입력을 숨겨 release status를 올리지 않고 source-preserving handoff로 남긴다.

**원전/입력:**

- https://arxiv.org/pdf/2008.04127
- https://arxiv.org/pdf/0903.2437
- https://arxiv.org/pdf/1404.7512
- https://arxiv.org/pdf/2504.12230
- https://arxiv.org/pdf/2411.16841v2

## G31. 일반 mode capability 통합 릴리스와 유한 epoch 종료

**선행:** G19, G24, G30 · **상태:** PLANNED / NOT_RUN · **수치 프로필:** M

**목표:** 구대칭·회전·다중물질에서 실제 검증된 조합의 일반 mode/response 지원을 통합하고 32노드 프로그램을 정직한 capability 상태와 함께 종료한다.

**이론 산출물:** 최종 지원 행렬: 모델·근사 차수·모드군·스펙트럼 class·관측량·정확도·검증 도메인의 곱에 대해 admissible/conditional/unresolved/unsupported를 명시한 연구용 solver 계약.

**제안 파일 책임:**

- `docs/full_gr/GENERAL_MODE_USER_GUIDE.md`
- `docs/full_gr/FINAL_CAPABILITY_MATRIX.md`
- `specs/full_gr/final_status.json`
- `artifacts/full_gr/G31/release_manifest.json`
- `python_frontend/tests/full_gr/test_g31_acceptance.py`

**소비/생산 interface:**

- exports: `CapabilityRegistry.lookup(model,physics,sector,observable)`
- exports: `GeneralRelease(scientific_claims,capability_matrix,reproduction,redistribution,closed_epoch)`

**수용 조건:**

- **AC-G31-01 [NOT_RUN]** — G19·G24·G30의 실제 검증 범위를 통합한 최종 행렬이 component 단독 통과를 미검증 조합 통과로 확장하지 않고 approximation order와 지원 mode/continuum class를 명시한다.
- **AC-G31-02 [NOT_RUN]** — 각 지원 계열의 대표 설치본 실행과 model-selection/unsupported-combination/partial-spectrum 결과가 공개 API와 문서대로 재현되며 허위 backend fallback이 없다.
- **AC-G31-03 [NOT_RUN]** — 복소 poles, unstable/neutral branches, continua/response, branch labels와 finite-domain accounting을 모두 적절한 결과 class로 전달하고 무한 spectrum 또는 모든 물리 조합 완비성을 주장하지 않는다.
- **AC-G31-04 [NOT_RUN]** — 정확히 32노드의 최종 상태, 128AC의 실제 disposition, 원시 evidence·source/build hashes·known unresolved·로컬 보존 경로를 고정하고 next_node=null로 epoch를 종료한다.

### G31 이론 연구 10단계

- [ ] **R1** 최종 목표를 입력 모델이 허용하는 일반 mode와 response를 계산하는 검증된 capability 집합으로 재확인하고 전역 무제한 '모든 것'이라는 광고 문구를 배제한다.
- [ ] **R2** G19 구대칭, G24 회전, G30 다중물질 조합의 원자료와 accuracy claims를 읽고 동일 convention·단위·background 의미로 번역한다.
- [ ] **R3** 회전 차수, magnetic equilibrium 근사, elastic/multifluid/thermal closure와 coupled spectrum의 가정을 결과별로 분리하여 한 개 full-GR 플래그로 압축하지 않는다.
- [ ] **R4** 단일 universal kernel과 공통 API 아래 검증된 operator families를 비교하고 후자의 물리 명시성과 독립 검증 가능성을 선택한다.
- [ ] **R5** capability conjunction 규칙을 도출하여 A모듈과 B모듈의 개별 검증이 A+B coupled operator의 정당성을 함의하지 않음을 release selector에 반영한다.
- [ ] **R6** discrete root list로 continuum을 오분류하거나 근축퇴 labels를 확정하거나 slow-rotation 결과를 rapid-rotation full 모델로 표시하는 혼동을 검사한다.
- [ ] **R7** 사용자 대표 요청을 capability registry에 대입해 정확한 backend·근사·결과 class·추가 데이터 요구가 결정되는지 finite examples로 검산한다.
- [ ] **R8** 지원·조건부·미해결·미지원 행을 실제 evidence에 따라 판정하고 전체 프로그램 종료와 모든 연구 문제 해결을 구분한다.
- [ ] **R9** 일반 mode 사용 지침에 모델 선택, l/m·overtone/domain 선택, damping·growth·continuum 해석과 불확실성 비교법을 작성한다.
- [ ] **R10** 새 노드를 증식시키지 않고 이번 epoch를 종료하며 미해결 과학 의무는 원인·보존 근거·재개 조건만 남긴다.

### G31 코딩 연구 10단계

- [ ] **C1** 세 릴리스 입력의 source/version compatibility와 schema를 확인하고 통합 기준 commit 및 허용 capability matrix를 pin한다.
- [ ] **C2** 공개 API dispatcher, material/background adapters, results exporter, installation manifests가 같은 capability key를 사용하는지 연결한다.
- [ ] **C3** 요청 physics 조합에 대해 정확히 한 verified path 또는 typed unsupported/unresolved 응답이 나오는 dispatch 규칙을 구현한다.
- [ ] **C4** 최종 통합 검증은 capability 대표 사례의 bounded set으로 제한하고 변경 없는 각 노드 전수 캠페인을 재실행하지 않는다.
- [ ] **C5** 통합 registry, CLI examples, full capability table, release manifest와 final DAG status를 작성한다.
- [ ] **C6** supported/unsupported/conditional 조합, mixed campaign, serialization, clean install, source/closure/rotation/field 변경 restart를 검증한다.
- [ ] **C7** 각 대표 실행의 실제 operator·BC·물질 coupling·approximation이 advertised claim과 일치함을 source receipt와 과학 residual로 확인한다.
- [ ] **C8** 성능·정확도 표를 family와 물리 영역별로 제시하고 서로 다른 mode 수·damping accuracy·배경 차원을 섞은 총괄 속도값을 만들지 않는다.
- [ ] **C9** 한 차례 final review에서 capability 과장, unknown의 zero 치환, 미검증 조합 승격과 evidence 누락을 확인하고 발견된 현재 결함만 보정한다.
- [ ] **C10** 실제 source/binary/input/evidence와 최종 status를 보존하고 승인된 push/readback 뒤 task-owned 작업물만 정리하며 next_node=null로 종료한다.

**Focused 검증 명령 — 구현 뒤 사용:**

```bash
PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_g31_acceptance.py
```

명령은 제안이며 현재 테스트 파일이 모두 존재하거나 실행됐다는 뜻이 아니다. 실제 science AC는 독립 근거를 함께 요구한다.

**종료/중단 조건:** G24/G30에서 미해결인 필수 capability를 지원됨으로 바꾸지 않는다. 해당 범위를 partial/unresolved로 남겨 유한 epoch를 종료하며 추가 연구는 별도 명시적 범위 결정 이후에만 시작한다.

**원전/입력:**

- repo:c78870f9127ef657a88f54751b6887bf5d3a5558:specs/production/dag_status.json
- plan:G19
- plan:G24
- plan:G30

