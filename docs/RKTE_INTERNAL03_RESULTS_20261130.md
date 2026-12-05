# NS_Cowling INTERNAL03 통합 결과

## 판정과 실제 변경

이번 통합은 **PASS_SCOPED**다. 최신 완료 N02의 native EOS state/grid, 조사 도중 완료된 N03의 유한 표면·phase-local TOV 계약, 기존 RKTE bridge를 같은 격리 branch에 결합했다. 기존 production worktree의 진행 중 변경을 복사하거나 수정하지 않았다. 원래 commit들을 merge parent로 보존했고, 다른 계보의 독립 검증기는 세 개 원본 파일만 정확한 SHA로 가져왔다.

실행된 source commit은 `7216bb7e160df3cbf24611493d750fbfea9202c0`다. N02 `c87cb20c991e63f24503a7bfa2225d96af83a5a2`, N03 `85dcc8395398735523dfd60a914cf895e515af90`, 이전 RKTE `d4ae08ada3e29752985275c02ac92ed8cefe2fae`, 독립 참조 `b21a9cb6a9d93283badbde4bc66c52b2b97a1d81`를 연결한다. 최종 published revision과 bundle identity는 별도 `PUBLICATION_RECEIPT.json`에 기록한다.

1. `rkte_bridge.py`가 N03 `solve_tov_contract`를 실제 호출한다. EOS source backend, center/cutoff metadata, 한쪽 phase state, 실행 commit과 bridge byte identity를 출력한다. 광학 입력은 실제 유한 표면 pressure와 `vacuum_matching=false`를 포함한다.
2. `internal_response.py`는 내부 조성 좌표의 수동적 선형 반응을 계산한다. 원래 좌표와 대칭 스펙트럼 좌표의 독립 계산을 함께 반환하고, 전체 평형·접근 가능한 정적 상태·DU 부분 평형을 구별한다.
3. `independent_reference.py`는 pinned log-pressure Fortran kernel의 typed adapter다. 입력의 단조성·phase jump·cutoff를 확인하고, source-exact native TOV와 별도의 RK4/표현 경로로 대조한다.

이 결과는 native nonradial Cowling에 화학 모드를 구현했다는 뜻이 아니다. 기존 f,p₁의 closure는 계속 `Gamma1=Gamma_eq`다. 내부 반응 모듈은 root의 실제 HHJ radial chemical quadrature에서 별도로 소비·검증됐다.

## 내부 반응의 정의와 확인

에너지/baryon을 e(n,x), 조성 Hessian을 H=e_xx, frozen-composition beta-imbalance의 분수밀도 미분을 d=−n e_nx로 둔다. H,d는 MeV, n은 fm⁻³, mobility M_c는 1/(MeV·local second)이면 반환 modulus는 MeV fm⁻³다. 직접 구현한 식은

\[
\delta P=K_f\frac{\delta n}{n}-n d^T\delta x,\qquad
\partial_\tau\delta x=M_c\left(d\frac{\delta n}{n}-H\delta x\right),
\]

\[
K(s)=K_f-n d^T\left(\frac{s}{a}I+M_cH\right)^{-1}M_cd,
\qquad a=\frac{d\tau}{dt_\infty}.
\]

Density factor는 **n**이다. `Kf`는 명시 입력이며 equilibrium EOS에서 임의 추론하지 않는다. `geometric_response`만 s[km⁻¹]에 c[km/s]를 명시적으로 곱한다. Inactive muon은 물리적 tangent space에서 제거한다.

M_c=L Lᵀ의 유효 range에서 B=LᵀHL을 대각화해 양의 rate γ_j와 비음수 weight A_j를 얻는다. K(s)=K_f−ΣA_jγ_j/(s/a+γ_j)와 원래 좌표의 선형 solve를 비교한다. Rank를 자르는 numerical tolerance와 양의 discarded eigenvalue를 결과에 노출한다. Root의 물리적 rate 보존 검증은 `rank_rtol=0`을 명시했고 실제 inactive muon만 제거했다.

DU 부분 평형에는 Q=range(M_DU)를 써서

\[
K_{\rm DU}=K_f-n d^TQ(Q^THQ)^{-1}Q^Td
\]

를 사용한다. 전체 K_eq=K_f−n dᵀH⁻¹d와 blocked-channel K_0를 섞지 않는다. 이 국소 constitutive response의 타당성과 전체 별 고유모드의 타당성은 별개다.

로컬 응답 검증은 단일 채널 해석식, n 정규화, lapse/c, 비가환 H/M, 조성 좌표변환, 양의 spectral weights와 positive-real viscosity kernel, rank-one DU, 중간 plateau, 비활성 muon 1D, 부적절한 입력 및 pole을 다뤘다. 처음 exact-pole 비교는 eigenvalue roundoff 때문에 실패했다. 64ε의 pole resolution으로 수정한 뒤 응답 11개 테스트와 원격 통합 22개 테스트가 통과했다. 이 실패는 구현의 특이점 판정 문제였으며 물리적 모델 실패로 분류하지 않는다.

Root는 실제 HHJ core quadrature **6075점씩 T=0.01, 0.1, 0.3 MeV**에서 같은 모듈을 소비했다. 원래 좌표·직접 계산·DU modulus 차이의 최댓값은 2.2737367544323206×10⁻¹³ MeV fm⁻³다. 해당 root 계산의 원래 좌표 결과에 대한 root 상대차는 최대 2.19084×10⁻⁷, 별도 native C++ 경로는 최대 4.25102×10⁻⁷였다. 사용 모듈 SHA256은 `ef7e1c545ef6438dce1e01e5d720444e68ec3a7919cb1b07303c8c5959c1bca2`다. 이 소비 근거는 `results/external_stellar_response_verification.json`에 보존했다.

## 실제 native anchor

EOS archive SHA256은 이전과 동일한 `299de43bb4f0a87ebfc4f1139ab3c8b51c344937ec3637cdff644e9ca8ab2c04`다. Baseline의 surface h=3×10⁻⁸, native samples=2049, phasewise TOV tolerance와 source-exact Cowling 경로를 유지했다. N02의 `fortran_state`와 N03의 `ns_cowling.tov_state.v1`이 실제 output controls에 들어 있음을 확인했다.

| 모델 | M/M☉ | R / km | f / Hz | p₁ / Hz | 이전 RKTE 대비 최대 mode 차이 / Hz |
|---|---:|---:|---:|---:|---:|
| M2 rapid | 1.399999999 | 14.420419617 | 1842.311657461 | 5143.719651355 | 2.19919×10⁻⁵ |
| M3 slow | 0.699999992 | 14.597941812 | 1564.244860033 | 3736.210581125 | 1.07232×10⁻⁴ |

Migration gate는 계산 전에 정한 ≤0.005 Hz와 background 상대차 ≤2×10⁻⁷이었다. 실제 최대 background 상대차는 2.45515×10⁻⁸이다. W/V node와 기존 mode identity gate도 baseline/refined 모두 통과했다.

표본 수·ODE tolerance를 함께 한 단계 정밀화했을 때 M2의 f,p₁ 변화는 +9.80924×10⁻⁶, +2.74952×10⁻⁵ Hz, M3는 +7.45981×10⁻⁵, −1.44855×10⁻³ Hz였다. 이는 joint refinement sensitivity이며 고유주파수 절대오차 상한이나 수렴 차수의 측정이 아니다.

표면 pressure는 약 1.16881×10¹³ Pa로 양수다. 유한 h cutoff의 Schwarzschild time normalization을 사용하며, 진공과의 물리적 junction을 해결한 것으로 해석하지 않는다. 표면과 각 interface의 low/high TOV state를 별도 JSON으로 보존했다.

## 독립 정적 비교와 오차 구분

독립 커널의 원본 `stellar.f90` SHA256은 `6025a471a3e753f7def47a9b691a9855b90dbab2c6660927b1703a3fdb954279`다. 같은 EOS·central pressure·유한 cutoff를 사용하되, log P/log ε table과 RK4 경로를 사용한다. 각 모델에 대해 samples/phase=513→1025를 같은 step cap 0.01에서 비교한 뒤 같은 1025 표에 대해 step cap을 0.005로 줄였다. 과거 대규모 campaign은 반복하지 않았다.

| 모델 | 최종 독립 δM/M | 최종 독립 δR/R | 표 정밀화 δR/R | RK4 step 정밀화 δR/R |
|---|---:|---:|---:|---:|
| M2 | −5.84143×10⁻⁸ | −6.02667×10⁻⁵ | +3.22878×10⁻⁵ | −7.84315×10⁻⁹ |
| M3 | −2.50833×10⁻⁷ | −1.53560×10⁻⁴ | +3.29681×10⁻⁴ | −1.39864×10⁻⁸ |

현재 비교에서 반지름의 source-table 표현 민감도가 RK4 step 민감도보다 크다. 이는 독립 커널과 source-exact 경로가 같은 보간법을 쓰지 않는다는 실제 수치적 효과다. 사전 gate인 5×10⁻⁴ 상대 M,R 기준 안에서 일치했으며, 이 차이를 mode frequency 오차로 전용하지 않는다. 독립 k₂와 Λ는 finite-cutoff diagnostics이며 이 실행으로 새 조석 관측량의 물리적 정확도를 주장하지 않는다.

## 실행·재현성·인계

GNU Fortran 13.3.0, Python 3.12.3, NumPy 2.4.2에서 실행했다. Source serial prebuild는 2.6815초, targeted pytest는 22 passed/0.77초, anchor/독립 계산 프로세스는 14.4731초였다. 각 job의 상한은 600초, BLAS/OpenMP는 1 thread였다. Task TMPDIR와 독립 build directory를 사용해 사용자 production cache를 건드리지 않았다.

`results/integration_results.json`은 전체 수치·환경·판정을 담는다. SHA256은 `8abe65ccb125a87ac0c40e11cfb4c563073e5fd53bc6663809f4ffdcf0b619c6`다. 간단한 비교 표는 `results/anchor_comparison.csv`, 새 광학 소비 입력은 `results/optical_backgrounds.json`, 실행 명령·exit·wall time·log hash는 `results/execution.json`이다. 원래 계산의 전체 density/mode CSV는 task Git branch의 `artifacts/rkte_internal03/outputs/`에 보존한다.

`C1_C10_RECORD.json`이 식→구현→검증→인계의 상태를 연결한다. Root의 6075점 소비 검증과 독립 C++ 경로는 응답 모듈에 대한 별도 구현 대조다. 본 agent가 작성한 adapter와 targeted tests는 자기 검증임을 구별한다. Native nonradial chemical modes, 실제 reaction-rate normalization의 외부 calibration, 완전한 진공 표면·rotation·radiative closure는 이 integration의 완료 주장에 포함되지 않는다.
