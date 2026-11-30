# NS_Cowling production solver 연구·개발 명세

**기준일: 2026-11-30 KST. Epoch: ns-cowling-production-v1-20261130.**

이 문서는 현재 저장소를 조사하여 만든 실행 가능한 연구계획이다. 전체 solver 업그레이드나 production 인증을 완료했다는 보고가 아니다. 고정 DAG는 **14개 노드, 22개 간선, 이론 140단계와 코딩 140단계, 수용조건 59개**로 구성된다. 미래 수용조건은 모두 `NOT_RUN`이다. 각 노드는 R1–R10의 이론 계약을 정리한 뒤 C1–C10을 수행한다. 구현이 이미 검증된 부분은 동일한 전제와 파일 identity가 유지될 때 근거를 재사용한다.

## 1. 목표, 범위, 성공의 의미

목표는 정해진 물리모형의 배경별과 고유진동수를 계산하고, 모드 식별·계산불확도·실패 이유를 보존하며, checkout 밖에 설치한 환경에서도 재현 가능한 연구 solver를 만드는 것이다. 단순한 실행 성공, 작은 matching determinant, 이전 파일과의 byte 일치 각각은 이 목표의 일부만 뒷받침한다.

필수 지원 범위는 다음과 같다.

| 항목 | production-v1 계약 |
|---|---|
| 배경 | 정적·비회전·구대칭·등방 perfect-fluid TOV |
| 섭동 | metric을 고정한 relativistic Cowling, polar, 검증 multipole \(\ell=2\) |
| 모드 | 양의 실수 고유진동수의 f, p1 후보 및 식별 근거 |
| Closure | cold equilibrium barotrope, \(\Gamma_1=\Gamma_{\rm eq}\) |
| EOS topology | smooth 경로와 기존 source contract의 정확히 한 개 sharp Maxwell jump |
| 전이 법칙 | no-surface-layer 아래 명시적으로 선택한 ideal slow 또는 rapid conversion |
| 표면 | source가 선언한 유한 양의 pressure/pseudoenthalpy cutoff를 보존한 모델; analytic oracle의 \(P=0\) 표면은 별도 case |
| 수치 구현 | production 계산은 기존 프로젝트의 Fortran 소유 원칙을 이어가고 Python은 요청·배열 전달·직렬화·작업 조정 담당 |
| 결과 | 값·단위·배경·모드 identity·source/build/config identity·오차 추정·미해결/기각/실패를 함께 반환 |

기존 코드의 일반 \(\ell\ge2\) 인자를 유지할 수 있지만, \(\ell=2\) 밖의 검증을 이번 출하 조건으로 추가하지 않는다. 신규 EOS390 생성, 원 논문 EOS 전체 복원, full-GR/QNM 감쇠, 회전, 자기장, 탄성 crust, superfluid, 유한온도, frozen composition, finite-rate conversion, 다중 sharp jump는 현재 DAG 밖이다. 별도의 future-scope 목록은 만들 수 있으나 현재 노드·간선·필수 수용조건에 자동 편입하지 않는다.

기존 smooth와 sharp endpoint 두 경로가 모두 필수다. 어려운 개별 case가 `UNRESOLVED`인 사실을 정확히 반환하는 것은 필요 기능이다. 그렇다고 임의의 모든 positive benchmark를 unresolved로 돌려 production 성공을 만들 수는 없다. Smooth oracle와 M2/M3 anchor의 필수 수치 claim은 실제로 충족해야 한다. B11–B14처럼 미해결 판정의 강건성을 조사하는 case는 그 상태와 원인을 보존하는 것이 수용조건이다.

## 2. 출발 소스와 authority

| 역할 | 고정 identity | 선택의 의미 |
|---|---|---|
| 조사 당시 default main | `546435b5bb2687283fea165357f0a01b3b662532` | 기본 브랜치의 현황; 후속 solver 연구의 대표 snapshot으로 사용하지 않음 |
| main tree | `fd22e6b442e25b0a82c3bb753b5cd781e2fc9f4d` | commit과 별도로 보존 |
| solver baseline | `e51dadd132125f0c5389da8c92c50b84eeb524e8` | C20 native TOV PCHIP, PR #19, 조사 당시 미병합 |
| solver baseline tree | `4cd3d48fc57b09b116455118a23a137bbbcec207` | 현재 local detached worktree의 실제 tree |
| 이후 EOS/HF donor | `b49d44bc0b2c774f4bd81ed6753f3795abddca6b` | PR #24; C20보다 5 commits 앞선 계보. 전체를 자동 통합하지 않음 |

C20와 최신 EOS/HF head에서 `stellar_cowling_native.py`, `stellar_sharp_native.py`, `pyproject.toml`의 Git blob이 같은 것은 조사로 확인했다. 전체 tree가 같다는 뜻은 아니다. 기존 main의 revert history와 미병합 PR 계보를 보존한다. N00에서 C20 기반의 분리된 integration 작업공간을 확정하며 원격 push/merge/tag는 이 계획 작성 작업의 수행 항목이 아니다.

source archive는 실제 bytes를 읽어 확인했다.

~~~text
data/eos_missing_data_recalc_20261119/artifacts/
EOS_ALL_REQUESTED_SOURCE_LOCKED_NESTED_20261119.zip
size: 4,413,310 bytes
Git blob: 5104f8af59bf34ca2f0e06ebd8026a447be5d4b8
SHA256: 299de43bb4f0a87ebfc4f1139ab3c8b51c344937ec3637cdff644e9ca8ab2c04
~~~

내부 `05_SPG5_PK1_10_WHOLE_STARS.zip`의 contract는 다음과 같다.

| source member | SHA256 |
|---|---|
| `FRESH_5x2_WHOLE_STARS/SPG_M2/maxwell/REPRESENTATION.json` | `59b7cb4671347c33c25133e6497e8be346b4e5b4f871eece9bcaf59155fd8765` |
| `FRESH_5x2_WHOLE_STARS/SPG_M3/css/REPRESENTATION.json` | `f23fb7020c9de1b65c99ac37690840f7a4d6611f3372409b015d8c3bd7e32f3b` |

Git blob SHA, ZIP SHA256, nested contract SHA256는 서로 다른 identity다. `specs/source_lock.json`은 15개 핵심 소스의 SHA256와 Git blob, 모든 source 입력 경로, 위 archive와 내부 contract를 기록한다. 이것은 모델의 물리적 참됨을 증명하지 않고 정확히 무엇을 계산하는지 고정한다.

## 3. 현재 코드의 근거와 production 격차

### 3.1 재사용할 과거 연구 성과

[C20 보고서][repo-c20]와 기계 기록은 native TOV PCHIP·dense output·batch metric geometry 이관을 기술한다. C19/C20의 과거 캠페인은 40 stars, 4,440 frequency shots, 287 raw candidates, 80 tracked f/p1 decisions와 네 scientific files의 byte 일치를 보고한다. Selected suite 73 passed/8 skipped 및 native 두 build의 31 assertions는 **과거 기록**이며 이번 환경에서 재실행한 값이 아니다.

과거 selected branch는 M2 f 20/20, p1 16/20, M3 f 16/20, p1 7/20였다. 기존 rejection과 unresolved는 삭제할 대상이 아니라 보존할 연구 결과다. 같은 이유로 단순히 candidate 수가 늘었다고 개선으로 판정하지 않는다.

첫 수학적으로 동등한 Hermite 이관은 80 selected decisions를 보존했으나 287 raw candidates 중 44개 admission 상태를 바꾸었다. 보고된 최대 accepted frequency 차이는 0.000416572 Hz, background 차이는 \(4\times10^{-8}\) 미만이었다. 이후 SciPy 1.17 연산 순서와 맞추어 byte parity를 얻었다. 이는 N06에서 residual conditioning을 조사할 구체적인 동기다. 그 숫자만으로 물리식 오류나 절대 정확도를 단정하지 않는다.

과거 같은 호스트의 단회 wall time은 C19 65.015313 s, C20 serial 48.677465 s, C20 2-process 24.820273 s였다. 원자료 `PERFORMANCE_FINAL.json`은 저장소에 tracked되어 있고 이번에 읽었다. Sparse checkout에 처음 없었던 것을 원격 파일 부재로 해석하지 않는다. 이 기록은 새 호스트의 예상 속도나 통계적 speedup 보장이 아니다.

### 3.2 이번에 직접 수행한 검사

| 검사 | 실제 결과 | 근거 범위 |
|---|---|---|
| Python sharp reference + continuation tests | 14 passed, 2.85 s | 기준 Python 경로와 synthetic/profile 동작; native 생산 구현 아님 |
| C17 original science receipt tests | 7 passed, 0.08 s | 원기록·해시·상태의 일관성; 별 재적분 0개 |
| C20 + original-science pytest collection | 29 collected | collection만 수행 |
| C20 wheel build | 성공 | package build 명령의 성공 |
| checkout 밖 installed native probe | 실패 재현: 필요한 source 경로 18개 모두 없음 | compiler 호출 이전의 설치 resource 탐색 실패 |
| 원 source ZIP 및 nested contract | 해시 일치, JSON 파싱, ZIP 무결성 확인 | bytes/구조 identity |
| 직접 유도식의 SymPy 검산 | 18개 scoped identity 통과 | TOV 중심, transfer, Abel weight, 독립 U 방정식·Robin 조건, kinetic integral |
| Wolfram Language 교차 계산 | slow/rapid determinant와 inverse 확인 | \(q,A,B>0\)의 조건부 대수식 |
| native C20 재계산 | `NOT_RUN / BLOCKED_ENV` | gfortran 부재. apt 설치는 호스트 dpkg 권한으로 거부됨 |

검사 로그와 재현 명령은 `evidence/` 및 `REPRODUCE_PREPARATION.md`에 있다. 이 작업에서는 solver 소스 수정이나 원격 변경을 하지 않았다. 향후 59개 수용조건을 위 부분 검사 결과로 채우지 않는다.

### 3.3 우선 해결할 실제 결함

| 소유 노드 | 근거 | 교정 범위 |
|---|---|---|
| N10 | `pyproject.toml`의 flat Fortran glob이 중첩 modes/structure/eos source를 빠뜨리고 ODEPACK vendor도 wheel에 없음 | wheel/sdist 의존 파일 폐포와 설치 후 실제 native smoke |
| N10 | `Path(__file__).parents[2]`에 의존한 C20 root 탐색이 installed layout에서 다른 위치를 가리킴 | 단일 resource resolution; read-only prefix와 사용자 cache |
| N10 | source bytes+literal flags key에 compiler/ABI/library identity가 빠지고 공유 `.tmp`를 사용 | 기존 `fortran_eos/build.sh`의 signature·lock·unique staging·atomic publish 재사용 |
| N02 | source EOS \(P,\epsilon,n,\mu\) 상태와 grid 생성 일부가 Python에 남음 | 기존 piece law의 native 이관; 새 EOS model 생성 제외 |
| N06–N09 | 작은 상태 차이에서 raw admission이 달라졌고 migration tolerance는 절대오차가 아님 | root conditioning, eigenfunction identity, 독립 oracle, 분리 오차 예산 |
| N11 | legacy public API와 C13–C20 연구 경로가 공존 | 실제 native 경로를 선택하는 공개 요청 계약과 끝까지 연결된 provenance |

DVODE COMMON 상태의 비재진입성과 기존 process-wide lock을 고려한다. Process 병렬화와 같은 process 내부 직렬화 계약을 검증하며 thread-safe라는 주장은 하지 않는다. 버전 범위 선언과 실제 지원 profile도 구별한다. 현재 broad SciPy requirement 전체를 이미 검증한 것으로 간주하지 않는다.

## 4. 물리·수학 계약

이 절의 식은 N01–N08의 구체적인 출발점이다. 정확한 source-law domain과 정칙성 가정 아래 직접 유도한 내용, 원전에서 가져온 법칙, 실제 계산한 항등식의 상태를 구별한다. 아래 식을 제공한 것만으로 미래 R/C 단계 전체가 완료되지는 않는다.

### 4.1 단위와 시간

\[
ds^2=-e^{2\Phi(r)}c^2dt^2+e^{2\Lambda(r)}dr^2+r^2d\Omega^2,\qquad
e^{-2\Lambda}=1-\frac{2Gm}{rc^2}.
\]

\(\epsilon\)은 **총 에너지 밀도**이고 \(m\)은 gravitational mass다. \(P,\epsilon\)의 SI 단위는 \({\rm J\,m^{-3}}\), \(\Phi,\Lambda\)는 무차원이다. 결과의 \(f=\omega/(2\pi)\)는 선언한 asymptotic-time normalization에 대한 cyclic frequency다.

\[
r_{\rm km}=r_{\rm m}/10^3,\quad
m_{\rm geom,km}=\frac{Gm_{\rm kg}}{10^3c^2},\quad
P_{\rm geom,km^{-2}}=10^6\frac{G}{c^4}P_{\rm SI},
\quad
\omega_{\rm geom,km^{-1}}=\frac{2\pi f_{\rm Hz}}{c_{\rm km/s}}.
\]

\(\epsilon\)도 \(P\)와 같은 변환을 쓴다. Source의 \(1\,{\rm MeV\,fm^{-3}}=1.602176634\times10^{32}\,{\rm J\,m^{-3}}\) 변환과 기존 \(c=299792458\ {\rm m/s}\), \(G=6.67430\times10^{-11}\ {\rm SI}\), nominal \(GM_\odot=1.3271244\times10^{20}\ {\rm m^3/s^2}\) convention을 보존한다. \(M_\odot\)를 다른 수치로 독립 교체하여 조용히 단위 차이를 만들지 않는다.

Pseudoenthalpy는 \(h=\int dP/(\epsilon+P)\)로 쓰고 enthalpy density는 \(\mathcal H=\epsilon+P\)로 쓴다. Cold one-parameter phase에서는 \(h=\log(\mu/\mu_{\rm surface})\). Maxwell 양측은 \(P,\mu\)가 같아도 \(n,\epsilon\)이 다르므로 \(h\)만으로 phase side를 결정할 수 없다. Sound-speed derivative는 실제 closure에 따른 \(\chi=dP/d\epsilon=c_s^2/c^2\)다. CompOSE의 서로 다른 thermodynamic derivative를 동일시하지 않는다 ([compose][compose]).

### 4.2 TOV, 중심, 유한 표면

\[
\frac{dm}{dr}=\frac{4\pi r^2\epsilon}{c^2},\qquad
\Phi'=\frac{G\left(m+4\pi r^3P/c^2\right)}
{c^2r^2\left(1-2Gm/(rc^2)\right)},\qquad
P'=-\mathcal H\Phi'.
\]

따라서 \(h'=-\Phi'\). Enthalpy-coordinate 적분은 기존 native 구현을 유지하고 독립 reference는 다른 좌표/연산자로 검증한다 ([lindblom][lindblom]).

Regular center의 다음 항은
\[
m=\frac{4\pi\epsilon_c}{3c^2}r^3+O(r^5),\quad
\Phi=\Phi_c+\frac{a}{2}r^2+O(r^4),\quad
P=P_c-\frac{\mathcal H_ca}{2}r^2+O(r^4),
\]
\[
a=\frac{4\pi G}{c^4}\left(\frac{\epsilon_c}{3}+P_c\right),\qquad
e^\Lambda=1+br^2+O(r^4),\quad
b=\frac{4\pi G\epsilon_c}{3c^4}.
\]

차원은 \(a,b\sim L^{-2}\)이고 \([m]={\rm kg}\)다. \(r_0>0\)에서 시작하며 중심이 작은 core나 phase jump를 이미 건너뛰지 않는지 확인한다.

기존 \(h_{\rm surface}=3\times10^{-8}\) 등 유한 cutoff에서는
\[
\Phi(R)=\tfrac12\log\!\left(1-\frac{2GM}{Rc^2}\right),\qquad
\Phi(r)=\Phi(R)-h(r)+h_{\rm surface}
\]
를 **truncated model의 시간 convention**으로 기록한다. \(P(R)>0\)인데 실제 vacuum-star junction을 정확히 만족한다고 주장하지 않는다. \(P=0\) 외삽은 source가 지원하지 않으면 수행하지 않는다. Cutoff 변화는 모델 민감도와 고정 모델의 수치오차를 구별하여 보고한다.

### 4.3 Cowling operator와 regularized variables

\[
\xi^r=\frac{e^{-\Lambda}W}{r^2}Y_{\ell m},\quad
\xi^\theta=-\frac{V}{r^2}\partial_\theta Y_{\ell m},\quad
\xi^\varphi=-\frac{V}{r^2\sin^2\theta}\partial_\varphi Y_{\ell m}.
\]

\(\int|Y_{\ell m}|^2d\Omega=1\), 시간 의존성 \(e^{i\omega t}\), 물리적 \(W[L^3]\), \(V[L^2]\)를 사용한다. Isotropic limit의 식은 원전과 대응시킨다 ([doneva][doneva]).

\[
Q=\left(\frac{\omega r}{c}\right)^2e^{\Lambda-2\Phi}V+\Phi'W,
\]
\[
W'=\frac{Q}{\chi}-\ell(\ell+1)e^\Lambda V,\qquad
V'=2\Phi'V-\frac{e^\Lambda}{r^2}W,\qquad
\Delta P=-\mathcal H\,\frac{e^{-\Lambda}}{r^2}Q.
\]

\(Q[L^2]\)이고 \(\Delta P\)는 pressure 단위를 갖는다. Regular variables
\[
w=W/r^{\ell+1},\quad v=V/r^\ell
\]
의 중심 조건은 \(w_0=-\ell v_0\)이다. \(w=w_0+w_2r^2+\cdots\), \(v=v_0+v_2r^2+\cdots\), \(q_c=1/\chi_c\), \(k=(\omega^2/c^2)e^{-2\Phi_c}\)라 하면
\[
(\ell+3)w_2+\ell(\ell+1)v_2
=q_c(kv_0+aw_0)-\ell(\ell+1)bv_0,
\]
\[
w_2+(\ell+2)v_2=2av_0-bw_0.
\]

이 식과 TOV 중심 계수는 symbolic identity로 검산했다. 실제 수치 startup의 개선 여부는 \(r_0\) sensitivity와 주파수 변화로 판정한다.

Boundary residual은 선언한 \(R\)에서 \(\Delta P=0\)다. Two-sided matching의 determinant zero, full-state join, eigenfunction regularity, mode identity, frequency uncertainty는 서로 다른 판정량이다.

같은 smooth phase에서 \(D=W_1V_2-V_1W_2\)는
\[
D'=(1/\chi+2)\Phi'D,\qquad
\left[\mathcal H e^{-\Phi}D\right]'=0
\]
를 만족한다. 이는 barotropic TOV와 해당 2변수 계의 조건부 Abel identity다. 전역 symplectic 구조, sharp-interface 자기수반성 또는 spectrum completeness의 증명으로 확대하지 않는다.

### 4.4 Sharp interface

원전의 slow/rapid 조건을 no-surface-layer, 공유 geometry, \(\omega\ne0\)의 current variables로 옮긴다 ([tonetto][tonetto]). Source→target orientation에서
\[
q_J=\frac{\mathcal H_s}{\mathcal H_t},\qquad
A=\frac{\omega^2}{c^2}e^{\Lambda-2\Phi}r,\qquad B=\Phi'
\]
라 두면
\[
\binom{w_t}{v_t}_{\rm slow}=
\begin{pmatrix}1&0\\(q_J-1)B/A&q_J\end{pmatrix}
\binom{w_s}{v_s},
\]
\[
\binom{w_t}{v_t}_{\rm rapid}=
\begin{pmatrix}q_J&(q_J-1)A/B\\0&1\end{pmatrix}
\binom{w_s}{v_s}.
\]

Slow는 \([w]=[\Delta P]=0\), rapid는 \([v]=[\Delta P]=0\)이며 후자는 \([\xi^r-\Delta P/P']=0\)와 조건부로 동치다. 각 transfer의 determinant는 \(q_J\), source/target 교환은 inverse, \(q_J\to1\)이면 identity다. 이 대수 관계는 SymPy와 Wolfram으로 확인했다.

작은 \(\omega\)에서 slow map의 \(B/A\)는 나쁜 좌표 표현이 될 수 있다. 그때 implicit traction 또는 다른 변수 표현 한 개를 기존 N05 안에서 비교할 수 있다. 유한 계산 실패를 전이 모드의 물리적 부재나 보편적 no-go로 해석하지 않는다. 실제 density jump와 ordinary derivative knot를 같은 smoothing/restart 사건으로 취급하지 않는다.

### 4.5 Eigenfunction norm과 추적

현재 displacement convention의 positive kinetic product는
\[
K_{ab}=\sum_{\rm phase}\int
\frac{\mathcal H}{c^2}e^{\Lambda-\Phi}
\left[\frac{W_a^*W_b}{r^2}+\ell(\ell+1)V_a^*V_b\right]dr.
\]

Physical amplitude에서 \(K[{\rm kg\,m^2}]\). Regular variables의 대괄호는 \(r^{2\ell}(w_a^*w_b+\ell(\ell+1)v_a^*v_b)\)다. Source profile의 \(W/\max|W|\)는 무차원이나 함께 같은 수로 나눈 \(V\)는 \(L^{-1}\)이므로 둘을 모두 무차원으로 취급하지 않는다. Relativistic normalization 문헌과 실제 변수 대응을 수행한다 ([counsell][counsell]).

Flat metric, constant \(\mathcal H\), \(\ell=2\), \(W=Ar^3\), \(V=-Ar^2/2\)의 판별 사례는
\[
K=\frac{\mathcal H A^2}{2c^2}(R^5-r_0^5).
\]

서로 다른 별의 overlap에는 phase별 좌표 transport 선택이 추가된다. 이것을 서로 다른 연산자의 orthogonality theorem으로 부르지 않는다. 기존 0.95 phase-shape overlap와 12% frequency-step gate는 compatibility 기록으로 보존하며 새 norm이 자동으로 이를 대체하지 않는다.

### 4.6 독립 reference의 구체적인 계산식

생산 two-variable shooting과 독립적으로 구현할 후보는 \(U=e^{-2\Phi}V\)의 2계 문제다. \(q=d\epsilon/dP\), \(\lambda=\omega^2/c^2\), \(L=\ell(\ell+1)\)라 하면
\[
W=-r^2e^{2\Phi-\Lambda}U',
\]
\[
U''+\left[\frac2r+(2-q)\Phi'-\Lambda'\right]U'
+\left[q\lambda e^{2\Lambda-2\Phi}-\frac{Le^{2\Lambda}}{r^2}\right]U=0.
\]

이는 각 smooth phase의 열린 구간 \(r>0\), \(r>2Gm/c^2\)에서 쓴다. \(\Phi''\)를 직접 수치미분할 필요가 없다. 중심 \(U=r^\ell(u_0+u_2r^2+\cdots)\), \(u_0\ne0\), 표면은
\[
U'(R)-\lambda\frac{e^{2\Lambda(R)-2\Phi(R)}}{\Phi'(R)}U(R)=0
\]
이다. 이 식의 operator 변환과 Robin 조건을 실제 symbolic residual 0으로 확인했다. 경계조건에 고유값이 들어간다는 점을 collocation/BVP formulation에 반영한다.

Smooth phase에서
\[
p=\mathcal H r^2e^{3\Phi-\Lambda},\quad
Q_{\rm SL}=L\mathcal H e^{3\Phi+\Lambda},\quad
w_{\rm SL}=q\mathcal H r^2e^{\Phi+\Lambda}
\]
이면 \(-(pU')'+Q_{\rm SL}U=\lambda w_{\rm SL}U\)다. 유한 cutoff에서는
\[
\int_0^R(p|U'|^2+Q_{\rm SL}|U|^2)dr
=\lambda\left[\int_0^R w_{\rm SL}|U|^2dr+
B_R|U(R)|^2\right],
\quad
B_R=\frac{\mathcal H(R)R^2e^{\Phi(R)+\Lambda(R)}}{\Phi'(R)}.
\]

Endpoint 항을 버린 고정경계 정리를 사용하지 않는다. 이 smooth identity를 sharp 전체 문제의 자기수반성·완비성 정리로 확장하려면 별도 interface 항이 필요하므로 그런 주장은 v1 수용조건에 넣지 않는다.

### 4.7 근과 정확도

단순근 \(F(f_\star)=0\), \(F'(f_\star)\ne0\)에서는 작은 residual perturbation에 대해
\[
\delta f\simeq-\frac{\delta F}{F'(f_\star)}
\]
이다. Flat/double root나 pole에서는 이 추정을 그대로 쓰지 않는다. Error interval이 acceptance 또는 identity threshold를 가로지르면 `UNRESOLVED`다. 부호변화 scan의 유한 window에 근이 없다는 관측으로 전체 spectrum에 모드가 없다고 결론내리지 않는다.

## 5. 수치 수용기준과 고정 검증 행렬

아래 값은 이번 계획의 **사전 제안 수용값**이다. 현재 solver가 달성했다고 측정한 값이 아니다. N01에서 물리·단위 계약과 함께 확정하고 결과를 보고 완화하지 않는다.

| 판정 | v1 요구값 | 용도 |
|---|---|---|
| 단위 왕복 | 비영 값 상대차 \(\le5\times10^{-13}\) | 변환 구현 |
| native source state | quantity별 상대 scale \(2\times10^{-10}\), zero 근방은 고정 절대 scale/endpoint series | 동일 source 법칙 이관 |
| smooth analytic \(M,R\) | 추정 상대 계산불확도 \(\le10^{-6}\) | 수치 오차 |
| identified f,p1 | \(u_f\le\max(0.1{\rm Hz},10^{-4}|f|)\) | 고정 물리모형의 계산불확도 |
| 독립 reference 비교 | \(|f_{\rm prod}-f_{\rm ref}|\le\max(0.3{\rm Hz},3\times10^{-4}|f|)\), 양쪽 uncertainty 병기 | 공통오차를 완전히 배제하는 정리는 아님 |
| well-conditioned transfer | 상대 invariant residual \(10^{-11}\) | 대수 구현 |
| Yoshida–Kojima 표 비교 | \(\bar\sigma=\omega/\sqrt{GM/R^3}\) 절대차 0.01 | 두 소수자리 표의 sanity check |
| 기존 migration | 0.005 Hz, background \(2\times10^{-7}\) | 과거 이관 비교 전용 |

오차 항은 source-law uncertainty, representation, center start, TOV integration, geometry interpolation, mode integration, root polishing, roundoff, surface model, Cowling/closure model discrepancy로 분리한다. 독립 stochastic error라는 근거 없이 RSS로 합치지 않는다. 수렴차수와 Richardson extrapolation은 실제 asymptotic regime을 확인한 범위에서만 적용한다. 표의 반올림 오차, reference 자체 불확도, full-GR 차이를 numerical truncation과 섞지 않는다.

`specs/benchmark_matrix.json`에는 **16개 case**가 완전히 열거되어 있다.

| Case | 정의 | 주 검증 |
|---|---|---|
| B01 | Constant-energy TOV, \(C=0.1,R=12\) km | 정확한 배경; test-only acausal EOS |
| B02 | Incompressible Cowling, \(C=10^{-5},\ell=2\) | Newtonian \(\omega^2=\ell GM/R^3\); Kelvin full-gravity 식과 구별 |
| B03–B04 | Energy-density \(n=1\) polytrope, \(C=0.1,0.2\) | 문헌 \((f,p1)=(1.52,3.43),(1.35,2.99)\) in \(\bar\sigma\), 독립 reference |
| B05–B06 | Rest-mass \(\Gamma=2\), \(P_c/(\rho_{0c}c^2)=0.05,0.15\) | energy-density polytrope와 구별, smooth f/p1 |
| B07–B08 | M2/M3 source, \(n_c=0.9n_{\rm low}\) | source는 유지하고 실제로 통과하는 jump 0개인 routing |
| B09–B10 | M2 rapid / M3 slow anchor | \(n_c=0.30385128926615257,\ 0.192510767556007\ {\rm fm^{-3}}\) |
| B11 | M2 density factor 0.55 | historical p1 unresolved, threshold/continuation |
| B12 | M3 factor 0.495 | tiny-core 다수 raw candidates, unresolved 보존 |
| B13 | M3 factor 0.75 | admitted f와 unresolved p1을 함께 기록 |
| B14 | M3 factor 1.05 | phase-overlap rejection과 midpoint evidence 구별 |
| B15 | 네 가지 invalid EOS 입력 | 정확한 거부와 실패 보존 |
| B16 | 네 가지 unsupported physics 입력 | closure·전이법칙을 묵시적으로 바꾸지 않음 |

B03/B04의 출판표는 energy-density polytrope다. \(\epsilon=\rho_0c^2+P/(\Gamma-1)\)인 rest-mass polytrope로 대체하면 같은 기준문제가 아니다 ([yoshida][yoshida]).

N09의 자동 계산 상한은 **6 cases × 16 configurations = 96 star/control jobs**다. 한 job은 한 별/한 control 설정에서 지정 f,p1을 시도하는 단위이며 scalar root 평가 한 번을 뜻하지 않는다. Middle-level baseline 하나, 7개 축의 다른 두 수준씩 14개, 최종 combined refinement 하나를 사용한다. 축은 center \(r_0\), TOV tolerance, geometry samples, source auxiliary samples, mode tolerance, root tolerance, arithmetic profile다. Surface sensitivity는 N03의 지원 범위 안 3수준 결과를 재사용한다. 전체 Cartesian sweep을 하지 않는다.

N00/N02는 B09/B10 두 anchor만 replay하고 기존 baseline을 재사용한다. N07은 보존 profile을 이용한다. N12는 B03/B04/B05/B06/B09/B10/B11/B13의 **8-case** workload를 serial/2-process 각각 7회 측정한다. Baseline과 최종 후보를 따로 비교하면 28 prebuilt samples, baseline을 그대로 유지하면 14개다. Cold build는 분리한다. 40-star/4,440-shot historical campaign은 N13에서 최종 source에 한 번 수행한다.

## 6. 유한·비증식 DAG와 실행 규칙

~~~mermaid
flowchart TD
  N00["N00 소스·범위"]
  N01["N01 물리·단위"]
  N02["N02 native EOS"]
  N03["N03 TOV"]
  N04["N04 Cowling"]
  N05["N05 sharp 전이"]
  N06["N06 근·조건수"]
  N07["N07 모드 식별"]
  N08["N08 독립 기준해"]
  N09["N09 오차·수렴"]
  N10["N10 설치·실행"]
  N11["N11 API·재개"]
  N12["N12 동일오차 성능"]
  N13["N13 최종 판정"]
  N00 --> N01
  N00 --> N10
  N01 --> N02
  N01 --> N08
  N02 --> N03
  N03 --> N04
  N04 --> N05
  N04 --> N06
  N05 --> N06
  N06 --> N07
  N03 --> N09
  N05 --> N09
  N07 --> N09
  N08 --> N09
  N02 --> N11
  N07 --> N11
  N10 --> N11
  N09 --> N12
  N11 --> N12
  N09 --> N13
  N11 --> N13
  N12 --> N13
~~~

기계 SSOT는 `specs/plan.json`이다. `specs/dag_lock.json`은 정확한 node 집합·간선·수용조건·계산예산의 identity를 보존한다. 개별 `specs/nodes/Nxx.md`와 완전판 Markdown은 이 JSON에서 생성한 사람용 보기다. 같은 요구를 여러 파일에서 독립적으로 수정하지 않는다.

1. **고정 구조.** 14 nodes/22 edges, root N00, sink N13만 허용한다. R6/C9의 검토를 새 node나 reviewer tree로 만들지 않는다. 신규 아이디어는 현재 DAG 밖에 기록한다.
2. **유한 후보와 repair.** 노드별 후보 최대 1–3개, 한 번의 bounded repair episode 안에서 생산적 수정·집중 재검증 최대 3회. 동일 명령의 원인불명 재시도는 최초 실행 후 1회까지만 허용한다. 원인·입력·수정 없는 반복은 중단한다.
3. **검토 상한.** 각 노드에 이론 R6와 코드 C9 검토 2회가 기본이다. 새 material risk가 실제 발생한 경우에만 추가 1회. 검토자는 하위 검토자를 재귀적으로 호출하지 않는다.
4. **자원 상한.** 모든 시도·실패·수정 계산을 node CPU/wall 예산에 누적한다. 합계 상한은 CPU 84,900 s = 23 h 35 min, wall 상한의 단순 합 114,600 s = 31 h 50 min이다. 이는 자동 계산의 ceiling이며 인력 개발기간이나 실제 완료시간 추정치가 아니다. Global process workers는 최대 4, process당 BLAS/OMP thread는 1이다.
5. **종료.** 수용조건 충족이면 `PASS_SCOPED`, 실질 실패면 `FAILED`, 환경·의존성 차단이면 `BLOCKED_ENV/BLOCKED_DEPENDENCY`로 해당 실행을 닫는다. 실패로 끝난 DAG도 유한하게 종료하지만 production 성공은 아니다. Blocked node의 후속은 새 연구를 열지 않고 정확한 부족 입력/명령을 남긴다.
6. **재개와 변경.** 누적 예산·실패 로그를 보존한 채 같은 고정 계약을 재개할 수 있다. 새로운 물리범위나 기준 변경이 필요하면 현재 epoch를 정확한 blocked/partial 결과로 닫고 별도 명세 변경으로 다룬다. 현재 epoch의 실패를 지우거나 node를 늘려 성공처럼 만들지 않는다.
7. **보존과 invalidation.** Byte-identical source/input의 기존 증거는 재사용한다. 변경된 의존성이 있으면 영향받는 claim만 무효화하고 기존 node 예산 내 필요한 검사만 수행한다. 과거 결과는 덮어쓰지 않는다. 실제 더 정확한 진단으로 새 production status가 달라지면 compatibility 결과와 새 결과를 모두 보존하고 근거를 제시한다.

준비 단계의 구조 validator는 위 파일 정합성과 evidence 참조 유무를 확인한다. 과학적 증명의 충분성이나 실제 실행 로그의 진실성을 자동 인증하는 도구가 아니다. Plan과 lock을 함께 바꾸면 파일쌍 자체만으로는 변경을 검출할 수 없으므로, 원래 lock checksum은 최종 packet과 독립 receipt에 보존한다.

### 6.1 병렬 실행과 공유 파일

N00 다음에 N01/N10, N01 다음에는 N02/N08/N10을 유한 process budget 안에서 준비할 수 있다. 수치 주경로는 N02→N03→N04→N05→N06→N07이다. N09는 이 경로와 독립 reference를 결합하고 N11은 물리결과와 설치 경로를 결합한다.

N10은 baseline 설치 동등성을 검사하므로 N09 완료를 먼저 요구하지 않는다. N07과 N08의 독립 mode-order 비교는 N09에서 수행하므로 숨은 N08→N07 간선이 없다. N02의 raw-root 민감도는 N06으로 넘겨 native EOS 이관에 후속 root 개발을 선행조건으로 넣지 않는다.

`allowed_write_targets`는 작업 소유 범위를 지정한다. 같은 파일을 두 노드가 소비·수정해야 하면 한 시점의 writer를 한 명으로 정하고 작은 patch 단위로 통합한다. 특히 native resource/cache 코드와 numerical adapter가 공유하는 파일은 무조건 동시에 수정하지 않는다. 이 조정은 새 scheduler를 개발할 과제가 아니다.

## 7. API, 상태, provenance의 완료 계약

N01은 물리적 request/result 의미를 확정하고 N11이 실제 JSON Schema와 공개 adapter를 완성한다. 제안 API는 기존 함수를 thin wrapper로 유지하거나 `run_request(request)` 하나로 모으는 두 후보 중 하나다. `compose-cowling run`과 `resume`는 **N11에서 구현할 미래 명령**이며 현재 존재한다고 가정하지 않는다.

| 필드 그룹 | 필수 내용 |
|---|---|
| 물리 요청 | EOS source hash, units, central parameter, ell, closure, phase law, surface policy, frequency window |
| 계산 설정 | TOV/mode/root controls, precision/compiler profile, grid/phase rules |
| 실행 | pending/running/completed/failed, exit code, actual backend, command, environment, stdout/stderr |
| 과학 판정 | accepted/unresolved/rejected/not_applicable, root status와 identity status의 분리 |
| 관측량 | M/R/f와 단위, profile normalization, 허용되지 않은 값은 null+reason |
| 오차 | 추정 항목, 방법, reference uncertainty, 평가하지 않은 항목의 UNKNOWN |
| 재현 | source tree, input/config/build hashes, cache identity, artifact hashes, receipt commit marker |

CLI 제안 exit code는 전체 요청 수용 0, request/schema 오류 2, build/runtime 환경 실패 3, 과학·수치 미해결/부분 실패 4다. Negative-control 요청의 올바른 rejection은 테스트 성공이지만 실제 연구 run이 accepted라는 뜻은 아니다.

Resume는 source/input/config/build/physics identity가 일치하고 completion marker 및 payload가 온전한 case만 재사용한다. `verify-existing`가 계산 없이 기존 결과를 검사한 경우 `recomputed_modes=0`을 유지한다. 저장된 파일 검증을 새 적분 evidence로 바꾸지 않는다.

Node 상태, 명제의 근거 상태, 개별 물리 case 상태는 분리한다. 근거 표기는 `established / literature-supported / derived / numerically checked / implementation-verified / conjectural / unresolved / blocked`를 사용하되 어떤 주장에 적용되는지 scope를 함께 쓴다.

## 8. 실행 준비와 현재 blocker

실행팩에는 실제 작동하는 `validate_plan.py`, `preflight.py`, `algebra_checks.py`, fixed DAG/targets/benchmark/source lock, 14개 node spec, evidence/record template, 이번 검증 원자료, 첫 N00 실행 packet이 있다. Future solver test 파일과 native 구현은 이 계획에서 새로 만들었다고 표시하지 않는다.

현재 source 검사와 계획 구조 검사는 실행 가능하며 실제로 수행했다. Native 계산은 gfortran 부재로 차단되어 있다. `apt-get install`은 호스트 권한 오류였고 자동 승인 심사 거절로 보고하지 않는다. 준비를 재개할 최소 조건은 **gfortran과 실제 BLAS link가 가능한 실행환경**이다. compiler 발견만으로 ABI/native smoke가 검증되었다고 하지 않는다.

다음 순서는 `START_N00.md`에 완전한 명령으로 있다: source identity 재확인 → 고정 N00 packet 적용 → 가능한 reference/receipt 검사 → native 환경 확인 → 두 anchor baseline → N01과 N10. 원 source ZIP은 이 packet에 복제하지 않았고 고정 commit/path/hash로 재취득할 수 있다.

최종 N13의 결과는 검증된 local release candidate 또는 정확한 blocked handoff다. 배포 payload와 제3자 파일 provenance를 확인하되 아직 확인하지 않은 project license를 임의로 만들지 않는다. 원격 게시나 merge를 이 준비 작업의 완료조건으로 추가하지 않는다.

## 9. 문헌·소스와 각 사용 범위

아래는 원전·공식 문서와 exact project snapshot이다. 검색 서비스의 메타데이터는 원문을 찾는 데만 사용했다. Yoshida–Kojima의 중복 검색 항목에 나타난 2022년을 출판년으로 사용하지 않았으며 publisher의 1997년으로 정정했다. CompOSE URL의 v3.00과 PDF 본문의 **Version 3.01 (2022-04-01)**도 구별했다.

- [Yoshida & Kojima, MNRAS 289, 117 (1997)][yoshida]: EOS 정의와 rounded Cowling frequency tables. 절대 precision oracle 아님.
- [Doneva & Yazadjiev, Phys. Rev. D 85, 124023 (2012)][doneva]: anisotropic 논문의 isotropic limit에서 displacement/operator/BC를 대응. 비등방 모형을 이번 scope에 추가하지 않음.
- [Tonetto & Lugones, Phys. Rev. D 101, 123029 (2020)][tonetto]: nonradial slow/rapid interface 조건; finite-rate law를 제공한 것으로 취급하지 않음.
- [Counsell et al., arXiv:2409.20178][counsell]: relativistic mode normalization과 thermodynamic closure 구별. 현재 변수·단위로 다시 대응.
- [Lindblom & Indik, Phys. Rev. D 86, 084003 (2012)][lindblom]: pseudoenthalpy TOV formulation. 새로운 inverse-EOS 연구 의무로 확대하지 않음.
- [CompOSE Reference Manual 3.01][compose]: thermodynamic quantities/derivatives, consistency와 source metadata.
- [SciPy 1.17 PchipInterpolator 공식 문서][scipy]: reference interpolation 의미와 재현 profile. Python PCHIP와 일치하는 것이 stellar accuracy 전체를 증명하지 않음.
- [C20 report][repo-c20], [기계 migration record][repo-migration], [kinetic-product note][repo-kinetic], [현재 solver source][repo-native], [package manifest][repo-package]: 프로젝트의 실제 식·구현·과거 결과와 준비 단계 관찰의 근거.

계획 정리는 physmath-research-loop v1.3.0의 R1–R10/C1–C10 계약, MathBox의 수학 검증, superpowers/skillquiver의 실행 계획, keystone의 현재 코드 근거를 함께 사용했다. Wolfram은 대수 교차 계산, SciSpace/Exa/Parallel은 원전·공식 문서 확인에 사용했다. 도구가 반환한 요약만으로 원전 확인이나 계산 완료를 대신하지 않았다.

[yoshida]: https://arxiv.org/pdf/gr-qc/9705081
[doneva]: https://link.aps.org/accepted/10.1103/PhysRevD.85.124023
[tonetto]: https://arxiv.org/html/2003.01259v2
[counsell]: https://arxiv.org/html/2409.20178v1
[lindblom]: https://ccom.ucsd.edu/~lindblom/Publications/92_PhysRevD.86.084003.pdf
[compose]: https://compose.obspm.fr/download/pdf/manual_v3.00.pdf
[scipy]: https://docs.scipy.org/doc/scipy-1.17.0/reference/generated/scipy.interpolate.PchipInterpolator.html
[repo-c20]: https://github.com/cosmosapjw-quantum/NS_Cowling/blob/e51dadd132125f0c5389da8c92c50b84eeb524e8/docs/COWLING_C20_NATIVE_TOV_PCHIP_20261123.md
[repo-migration]: https://github.com/cosmosapjw-quantum/NS_Cowling/blob/e51dadd132125f0c5389da8c92c50b84eeb524e8/data/cowling_c20_native_tov_pchip_20261123/MIGRATION_FINAL.json
[repo-kinetic]: https://github.com/cosmosapjw-quantum/NS_Cowling/blob/e51dadd132125f0c5389da8c92c50b84eeb524e8/docs/COWLING_KINETIC_PRODUCT_MAXWELL_20261123.md
[repo-native]: https://github.com/cosmosapjw-quantum/NS_Cowling/blob/e51dadd132125f0c5389da8c92c50b84eeb524e8/python_frontend/compose_eos/stellar_cowling_native.py
[repo-package]: https://github.com/cosmosapjw-quantum/NS_Cowling/blob/e51dadd132125f0c5389da8c92c50b84eeb524e8/pyproject.toml


---

# 노드·의존성·예산 일람

모든 예산은 자동 계산의 ceiling이며 개발 소요시간 추정이 아니다.

| 노드 | 완료할 결과 | 선행 | CPU s | wall s | workers | AC |
|---|---|---|---:|---:|---:|---:|
| N00 | 소스 authority·재현 baseline·유한 scope 확정 | — | 1200 | 2400 | 2 | 4 |
| N01 | 물리·단위·관측량·상태 schema 계약 | N00 | 900 | 2400 | 2 | 4 |
| N02 | 기존 source EOS 상태·sampling의 native Fortran 완결 | N01 | 7200 | 14400 | 2 | 5 |
| N03 | TOV 중심·유한 압력 표면·phase event를 닫은 배경 solver | N02 | 3600 | 7200 | 2 | 4 |
| N04 | Cowling operator·정칙성·경계·norm의 의미론적 계약 | N03 | 3600 | 7200 | 2 | 4 |
| N05 | 한 개 sharp Maxwell interface의 slow/rapid conditional release | N04 | 7200 | 14400 | 2 | 4 |
| N06 | 유한 주파수 창의 근 탐색과 조건수 | N04, N05 | 7200 | 3600 | 4 | 4 |
| N07 | eigenfunction에 근거한 모드 식별과 추적 | N06 | 3600 | 1800 | 4 | 4 |
| N08 | 독립 기준문제·reference solver·검증 oracle 묶음 | N01 | 7200 | 14400 | 2 | 4 |
| N09 | 관측량 오차 예산과 수치 수렴 인증 | N03, N05, N07, N08 | 14400 | 7200 | 4 | 5 |
| N10 | 설치·빌드·ABI·캐시·프로세스 안전성 | N00 | 3600 | 7200 | 2 | 5 |
| N11 | 공개 API·CLI·결과 schema·provenance·restart의 완결된 연구 실행 | N02, N07, N10 | 3600 | 7200 | 2 | 4 |
| N12 | 동일오차 성능과 한정된 배치 campaign | N09, N11 | 14400 | 14400 | 2 | 4 |
| N13 | 유한 release 판정·재현 packet·연구 사용예 완결 | N09, N11, N12 | 7200 | 10800 | 2 | 4 |

합계: 14 nodes / 22 edges / 280 stage instructions / 59 acceptance criteria.


---

# 노드별 상세 실행 명세

# N00 — 소스 authority·재현 baseline·유한 scope 확정

default main과 미병합 연구 계보를 구별하고, C20 solver를 후보로 검증하여 전용 integration branch의 과학·코드·입력 baseline을 고정한다. 기존 smooth 및 한 개의 sharp Maxwell jump를 갖는 ell=2 Cowling 연구 범위와 전체 DAG의 비증식 규칙을 문서화한다.

**선행:** 없음 · **요구사항:** REQ-N00
**현재 상태:** READY · 미래 수용조건은 모두 NOT_RUN.
**자동 계산 상한:** CPU 1200 s, wall 2400 s, workers 2, 후보 2개.
**노드 내부 상한:** repair episode 1개/생산적 수정 최대 3회, 동일 blind retry 최대 1회, 기본 검토 R6/C9와 material risk 추가 검토 최대 1회.

## 입력과 산출물

경로는 대상 solver 저장소 root 기준이다. source는 고정 C20의 출발 파일, upstream은 선행 노드가 생성할 산출물이다. 선행 구현이 바꾼 source는 해당 upstream receipt의 새 commit/tree를 함께 소비한다.

| 종류 | 소유자 | 경로 |
|---|---|---|
| source | C20 | `README.md` |
| source | C20 | `PROGRESS.md` |
| source | C20 | `pyproject.toml` |
| source | C20 | `docs/COWLING_C20_NATIVE_TOV_PCHIP_20261123.md` |
| source | C20 | `data/cowling_c20_native_tov_pchip_20261123/RESUME.md` |
| source | C20 | `data/cowling_c20_native_tov_pchip_20261123/MIGRATION_FINAL.json` |
| source | C20 | `data/eos_missing_data_recalc_20261119/artifacts/EOS_ALL_REQUESTED_SOURCE_LOCKED_NESTED_20261119.zip` |
| source | C20 | `python_frontend/compose_eos/stellar_cowling_native.py` |
| source | C20 | `python_frontend/compose_eos/stellar_sharp_native.py` |
| source | C20 | `.github/workflows/fortran-eos-ci.yml` |

**생성할 산출물 — 현재 PLANNED_NOT_CREATED**

- `docs/production/N00_SOURCE_BASELINE.md`
- `artifacts/production/source_manifest.json`
- `artifacts/production/baseline_inventory.json`
- `artifacts/production/preflight_result.json`
- `artifacts/production/baseline_replay/`
- `specs/production/source_baseline_lock.json`

**수정 소유 범위**

- `docs/production/`
- `specs/production/`
- `artifacts/production/`

## 수용조건

다음 명령·파일은 미래 구현 뒤 실행할 계약이다. 현재 준비 단계에서 실행한 것으로 읽지 않는다.

### AC-N00-01 — NOT_RUN

main 546435b5bb2687283fea165357f0a01b3b662532, C20 e51dadd132125f0c5389da8c92c50b84eeb524e8, latest EOS/HF b49d44bc0b2c774f4bd81ed6753f3795abddca6b의 commit/tree·관계·미병합 상태를 기록하고, 실제 채택 baseline과 선택 이유를 하나로 확정한다.

**검증:** git rev-parse, git merge-base/ancestor 비교, 고정 SHA 파일 identity 대조 및 source_manifest 검사. main의 LA11 revert를 역전하거나 PR을 자동 merge하지 않는다.

### AC-N00-02 — NOT_RUN

source archive의 bytes SHA256가 299de43bb4f0a87ebfc4f1139ab3c8b51c344937ec3637cdff644e9ca8ab2c04와 일치하고, M2 Maxwell/M3 CSS의 실제 REPRESENTATION.json 경로와 내부 파일 해시가 존재한다.

**검증:** ZIP 안전한 read-only inventory, 전체 SHA256, 지정 두 contract의 파싱·hash 기록. Git blob SHA와 archive SHA256를 다른 필드에 보관한다.

### AC-N00-03 — NOT_RUN

현재 호스트의 Python/NumPy/SciPy/compiler/BLAS 및 source·wheel 실행 경로를 확인하고, C20 baseline 재현의 실행·미실행·skip을 정확히 기록한다. production 승격을 요구하지 않는 N00에서는 확인된 환경 blocker도 유효한 종료 기록이지만 downstream 수치 PASS로 전이되지 않는다.

**검증:** read-only preflight, selected pytest collection 및 compiler가 있는 승인 환경에서 C20 재현 명령. 현재 준비 결과인 29 collected, gfortran 부재, apt 권한 거부, installed native 18-path failure는 이번 과거 준비 근거로 연결한다.

### AC-N00-04 — NOT_RUN

새 integration 작업은 C20 기반 별도 branch/worktree에서 시작하고 원래 source lock·M2/M3 rejected/unresolved 결과·원래 gate를 보존한다. 본 DAG 노드·간선·node budget을 고정하며 신규 EOS 모델 재건은 active DAG에 추가하지 않는다.

**검증:** baseline/branch/status manifest와 DAG validator, dirty 파일 처리 기록, 범위 및 parked-extension 목록의 수동 일치 검토.

## 이론 연구 R1–R10

순서대로 수행하고, 재사용 가능한 식·계산은 source identity와 전제를 확인한 뒤 인용한다. R10에서 C1의 입력을 고정한다.

### R1. 목표와 연구 계약

연구 목표·계약: production의 대상 결과를 비회전 구대칭 cold barotropic ell=2 polar Cowling 고유진동수·배경·mode identity·수치오차 보고로 고정한다. smooth와 정확히 한 개의 sharp jump 및 ideal slow/rapid conversion을 포함하는 scope 표를 반환하고, EOS390 신규 모델 재건·full-GR·회전·추가 multipole은 이 DAG의 의무에 넣지 않는다.

### R2. 원전·기존 근거 재사용

문헌조사·기존 성과 재사용: C20 보고서, C19/C17의 보호계약, main revert history, 최신 EOS/HF source-quarantine 기록을 읽고 재사용 가능한 식·테스트·입력·실패를 추출한다. 이전 보고서의 PASS와 이번 실행 결과를 별도 열에 둔 evidence inventory를 만든다.

### R3. 전제와 주장 정합성

주장·전제 정합성 검토: README의 public API, 실제 compose_eos.stellar_*_native 경로, source archive와 M2/M3 결과의 연결을 대조한다. migration equivalence, source fidelity, absolute numerical accuracy, Cowling approximation error를 혼합한 문장이 있으면 정확한 주장 범위로 교정한다.

### R4. 유한 후보 탐색

발산적 가설·모델 탐색: C20를 직접 기반으로 삼는 방안과 latest EOS/HF에서 동일 solver 부분만 수용하는 방안 두 개만 비교한다. source authority·미검증 변경 유입·replay 비용을 표로 비교하고, C20 우선 선택의 근거와 필요한 donor 파일만 명시한다.

### R5. 구성적 유도와 증명

구성적 수학 유도·증명: scientific claim→입력 contract→식→구현→기존 검증의 의존 관계를 실제로 작성한다. byte identity가 보장하는 재사용 범위와 source/closure/algorithm 변경이 요구하는 semantic 재검증 범위를 구분한 baseline invalidation 규칙을 반환한다.

### R6. 독립 검증과 심사

독립 검증·적대적 심사: 독립 검토자 한 명에게 세 commit과 source archive identity, 선택한 scope, baseline inventory를 주어 권위 혼동과 보존 누락만 검사하게 한다. 실제 finding은 파일·영향·최소 수정으로 닫고 추가 reviewer tree는 만들지 않는다.

### R7. 판별 계산

판별 검증·경량 계산: source archive hash와 내부 contract 접근, 핵심 세 파일의 C20/latest blob 동등성, dependencies가 실제로 있는지 확인한다. compiler가 없을 때는 collection/파싱까지만 실행하고 native 재현은 환경 blocker 및 정확한 실행 명령으로 반환한다.

### R8. 과학적 결과 판정

과학적 결과 판정: baseline으로 채택할 commit과 재사용할 과거 근거를 확정하되, 실행되지 않은 absolute accuracy나 mode completeness를 승격하지 않는다. 확인된 packaging 실패는 구현/배포 문제, compiler 부재는 환경 문제, 미해결 mode는 과학·수치 의무로 각각 기록한다.

### R9. 계산·구현 계약

이론 정식화·계산 연결: N01–N02가 소비할 source identity, 지원 topology, physical closure, 현행 finite-cutoff 의미, protected outputs와 error taxonomy를 작성한다. 모든 downstream 노드는 이 계약을 입력으로 받게 하고 새 목표는 parked-extension 항목으로만 남긴다.

### R10. 연구 정리와 인계

연구 정리·체크포인트: source authority 결정, 기존 근거의 재사용 범위, 실제 unresolved 의무, R1–R9 결과 위치를 N00 체크포인트에 저장한다. 이론 지침의 완료를 기록한 뒤에만 아래 C1을 시작하며, 그 자체로 solver 완성을 선언하지 않는다.

## 코딩 연구 C1–C10

구현·시험의 실제 결과를 보존한다. 계획에 존재하는 test 이름과 실제 실행한 test를 구별한다.

### C1. 목표와 기준 결과

목표·기준 결과 설정: N00 R10의 baseline을 읽고 checkout SHA, clean/dirty 상태, fixture hash, selected tests의 예상 역할을 고정한다. 지금 수행할 것은 baseline 재현·준비임을 명시하고 새 production tests는 이 계획 시점에 생성되었다고 주장하지 않는다.

### C2. 코드·수식·데이터 조사

코드·수식·데이터 조사: compose_cowling.solver의 legacy executable 경로와 compose_eos.stellar_sharp_native의 C20 경로를 호출도에 표시한다. native source/build/data dependency가 wheel 및 checkout에 각각 포함되는지 확인하고 source closure inventory를 반환한다.

### C3. 알고리즘·수치 설계

알고리즘·수치기법 설계: immutable source manifest와 mutable execution receipt를 분리하고, 실행 receipt에 command·source SHA·환경·exit code·stdout/stderr·skip 이유를 남기도록 설계한다. 재현 실패 시 원 입력·기존 결과를 보존하는 run-directory 규칙을 정한다.

### C4. 구현 소유권과 병렬화

구현 계획·병렬화 설계: source inventory와 환경 inspection은 독립적으로 실행하되 build 및 native replay는 순서대로 수행한다. 최대 두 작업자와 이 노드의 CPU/wall 상한을 적용하고, DVODE 호출은 공유 스레드로 병렬화하지 않는다.

### C5. 실제 구현

코드 구현: source manifest·preflight·baseline replay wrapper만 작성하고 고정 SHA와 fixtures를 전용 integration 작업공간에 연결한다. 기존 solver 물리식을 변경하거나 main으로 commit/push/merge하는 행동은 이 단계에 포함하지 않는다.

### C6. 소프트웨어 검증과 디버깅

소프트웨어 검증·디버깅: manifest에서 일부러 틀린 SHA, 누락 fixture, 다른 source root, gfortran 미탑재를 입력해 정확한 상태가 나오는지 검사한다. clean wheel probe의 18개 누락 경로와 vendor ODEPACK/nested modes 누락을 release 노드에 추적 가능한 결함으로 전달한다.

### C7. 물리·과학 검증

물리적·과학적 검증: 원 archive에서 두 contract를 읽어 M2의 Maxwell/rapid와 M3의 CSS/slow, Gamma1=Gamma_eq, 현행 surface cutoff 및 보호 gate가 실행 설정과 일치하는지 확인한다. 과거 admitted/rejected/blocked branch counts를 baseline 데이터로 보존한다.

### C8. 정확도·비용 검증

수치 정확도·성능 검증: compiler가 준비된 동일 환경에서 C20 selected suite와 bounded baseline replay를 실제 실행하고 root/background/status 차이를 보고한다. 원래 0.005 Hz·2e-7 migration tolerances와 이번 수치 정확도 목표를 구별하며 host 성능을 과거 5900X 측정과 직접 동일시하지 않는다. 전체 40-star campaign은 여기서 반복하지 않고 B09/B10 두 anchor와 selected focused suite만 실행한다; full replay는 N13에 한 번 배정한다.

### C9. 독립 코드 검토

독립 코드 심사·개선: 새 manifest/wrapper와 baseline 선택만 한 번 독립 검토한다. 원본 파일 덮어쓰기·자동 merge·잘못된 PASS 승격·skip 은폐가 없음을 실제 로그와 대조하고 지적된 최소 결함만 교정한다.

### C10. 판정과 실행 인계

배포 판정·실행 인계: source/환경/실행 상태가 재현 가능한 N00 결과를 저장하고 N01 시작 packet을 반환한다. 환경 의존성이 남으면 해당 명령만 BLOCKED_ENV로 남기며, N00 계획·준비 완료와 native scientific replay 완료를 별도로 기록한다.

## 종료·실패·재개

새 노드 생성 없이 N00 내부에서 최대 두 번의 근거 있는 수정·재실행만 허용한다. 동일 조건의 install/permission 요청을 반복하지 않는다. hash mismatch는 SOURCE_MISMATCH, compiler 부재는 BLOCKED_ENV, baseline 선택 미해결은 BLOCKED_INPUT으로 종료하고 해당 실행 의존 경로를 멈춘다. 이미 보존한 과거 근거와 독립적으로 가능한 문서 계약은 계속 작성할 수 있다.

한 개 node_record에 R/C 근거, 실제 명령·source/input/build identity, 모든 AC 상태, 누적 예산, 남은 최소 행동을 기록한다. 다른 노드가 필요한 새 요구는 기존 DAG 밖에 보존하고 현재 노드를 증식시키지 않는다.


---

# N01 — 물리·단위·관측량·상태 schema 계약

SI 기반 기존 경로와 C20의 geometrized-km 경로를 같은 물리 정의로 연결하고, 식·가정·초기/경계조건·출력값·오차·실패 상태의 production 계약을 고정한다. 고유진동수의 source uncertainty, numerical uncertainty, Cowling model discrepancy를 구분한다.

**선행:** N00 · **요구사항:** REQ-N01
**현재 상태:** NOT_STARTED · 미래 수용조건은 모두 NOT_RUN.
**자동 계산 상한:** CPU 900 s, wall 2400 s, workers 2, 후보 2개.
**노드 내부 상한:** repair episode 1개/생산적 수정 최대 3회, 동일 blind retry 최대 1회, 기본 검토 R6/C9와 material risk 추가 검토 최대 1회.

## 입력과 산출물

경로는 대상 solver 저장소 root 기준이다. source는 고정 C20의 출발 파일, upstream은 선행 노드가 생성할 산출물이다. 선행 구현이 바꾼 source는 해당 upstream receipt의 새 commit/tree를 함께 소비한다.

| 종류 | 소유자 | 경로 |
|---|---|---|
| upstream | N00 | `artifacts/production/source_manifest.json` |
| upstream | N00 | `docs/production/N00_SOURCE_BASELINE.md` |
| source | C20 | `oscillation_source/notes/equations/tov.md` |
| source | C20 | `oscillation_source/notes/equations/cowling.md` |
| source | C20 | `oscillation_source/notes/equations/interface.md` |
| source | C20 | `oscillation_source/support/src/ns_units.f90` |
| source | C20 | `oscillation_source/support/src/ns_physical_constants.f90` |
| source | C20 | `python_frontend/compose_eos/stellar_background.py` |
| source | C20 | `python_frontend/compose_eos/stellar_cowling.py` |
| source | C20 | `python_frontend/compose_eos/stellar_sharp.py` |
| source | C20 | `docs/COWLING_KINETIC_PRODUCT_MAXWELL_20261123.md` |

**생성할 산출물 — 현재 PLANNED_NOT_CREATED**

- `docs/production/N01_PHYSICS_CONTRACT.md`
- `specs/production/units_and_observables.json`
- `specs/production/request_contract.json`
- `specs/production/result_contract.json`
- `artifacts/production/unit_and_contract_checks.json`
- `python_frontend/tests/production/test_units_and_contract.py`
- `specs/production/benchmark_matrix.json`

**수정 소유 범위**

- `oscillation_source/support/src/ns_units.f90`
- `oscillation_source/support/src/ns_physical_constants.f90`
- `python_frontend/compose_eos/stellar_background.py`

## 수용조건

다음 명령·파일은 미래 구현 뒤 실행할 계약이다. 현재 준비 단계에서 실행한 것으로 읽지 않는다.

### AC-N01-01 — NOT_RUN

metric (-,+,+,+), asymptotic time, r·m·P·epsilon·omega·W/V의 정의와 단위를 고정한다. SI↔MeV/fm^3↔geometrized km 및 f↔omega/c round trip의 상대차는 비영 기준값에서 5e-13 이내이며 zero에는 별도 정확한 기대값을 쓴다.

**검증:** 독립 decimal/high-precision 상수 계산 및 단위 변환 tests; c, G를 명시하고 M_sun nominal GM convention을 기록한다. 계획상 새 tests는 아직 NOT_RUN이다.

### AC-N01-02 — NOT_RUN

TOV와 Cowling 식, regularized w=W/r^(ell+1), v=V/r^ell, 중심 series와 finite-surface DeltaP=0, 한 jump의 slow/rapid 조건이 식–함수–test로 연결된다. ell=2, Gamma1=Gamma_eq를 요청 및 결과에 명시한다.

**검증:** 독립 기호 검산, dimension/sign check, exact equation-to-code table 및 unsupported-closure/topology request의 명시적 거부 검사.

### AC-N01-03 — NOT_RUN

결과 schema는 mass/radius/frequency의 유효한 units, source/solver/environment identity, cutoff, closure, mode identity, uncertainty components, 실제 execution/check status를 필수로 담는다. root 미발견·식별 모호·환경 실패를 물리적 mode 부재와 구별한다.

**검증:** valid/invalid fixture validation과 round-trip serialization; NaN/Infinity·단위 누락·오류인데 frequency 성공값을 내는 입력을 거부한다.

### AC-N01-04 — NOT_RUN

source-law error, discretization/ODE/root/center/surface/representation errors, Cowling-vs-full-GR discrepancy의 정의와 추정 의무가 별도 필드에 있다. 기존 migration limits를 absolute physical accuracy로 전환하지 않는다.

**검증:** uncertainty examples 및 finite-cutoff 결과 해석을 독립 검토; available evidence가 없는 오차 항목은 UNKNOWN/NOT_EVALUATED로 표현한다.

## 이론 연구 R1–R10

순서대로 수행하고, 재사용 가능한 식·계산은 source identity와 전제를 확인한 뒤 인용한다. R10에서 C1의 입력을 고정한다.

### R1. 목표와 연구 계약

연구 목표·계약: N00 범위 안의 stationary spherical perfect-fluid 배경, ell=2 polar Cowling, equilibrium-barotropic perturbation을 정의한다. 입력 EOS의 미시모형 fidelity와 solver가 푸는 방정식의 정확도를 구별하는 convention 문서를 시작한다.

### R2. 원전·기존 근거 재사용

문헌조사·기존 성과 재사용: 저장소 TOV/Cowling/interface 노트와 primary Cowling 및 Tonetto–Lugones 원전을 대조한다. C20의 kinetic-product 유도는 기호와 W/V convention을 맞춘 뒤 재사용하고, full-GR 차이에 관한 문헌은 model-error 설명으로만 연결한다.

### R3. 전제와 주장 정합성

주장·전제 정합성 검토: epsilon을 total energy density, mass를 gravitational mass로 고정하고, old SI 변수와 C20 m_geom=GM/c^2·km^-2 thermodynamics를 대응시킨다. nu=2Phi 여부, angular frequency와 cyclic frequency, displacement 정규화, sound-speed dP/depsilon를 코드별로 대조한다.

### R4. 유한 후보 탐색

발산적 가설·모델 탐색: 내부 SI와 내부 geometrized-km 두 표현을 비교하되 기존 C20 core의 km 표현을 유지하는 최소 변경안을 우선한다. public request에서 명시적 unit label을 요구하는 방안과 단일 canonical input format의 장단점을 비교하고 한 계약으로 수렴한다.

### R5. 구성적 유도와 증명

구성적 수학 유도·증명: p_geom=G p_SI/c^4×10^6, epsilon_geom=G epsilon_SI/c^4×10^6, m_geom[km]=G M_SI/(1000c^2), omega_geom=2pi f/(c/1000)를 유도한다. h=int dP/(epsilon+P)=ln(mu/mu_surface), TOV·Cowling regularized 변수, DeltaP와 slow/rapid jump조건을 같은 notation으로 유도해 계산식 표를 반환한다.

### R6. 독립 검증과 심사

독립 검증·적대적 심사: metric·frequency·energy-vs-mass-density 부호와 c powers, W/V 물리 차원 및 profile normalization을 독립 검토한다. finite h_surface에서 Schwarzschild normalization을 적용한 모델과 실제 zero-pressure surface의 차이를 명시하고 cutoff 오차 의무를 남긴다.

### R7. 판별 계산

판별 검증·경량 계산: 고정 물리 상수의 독립 고정밀 변환, weak-field limit, center leading order, surface DeltaP 및 rapid [V]=0의 조건부 algebra를 검산한다. 계량·주파수·한 jump 가정이 바뀌면 적용되지 않는 결과를 별도 표시한다.

### R8. 과학적 결과 판정

과학적 결과 판정: 유도된 식은 derived, CAS/수치 대조는 checked, 아직 구현되지 않은 schema/validator는 planned로 판정한다. Cowling 해를 full-GR mode나 damping prediction으로 승격하지 않고 계산 대상 관측량의 정확한 의미를 확정한다.

### R9. 계산·구현 계약

이론 정식화·계산 연결: request/result schema에 units, closure, phase law, finite cutoff, eigenfrequency convention, mode identity, error components를 연결한다. 각 scientific field가 어느 식과 code path에서 나오는지 및 값이 정의되지 않을 때의 null/status 규칙을 작성한다.

### R10. 연구 정리와 인계

연구 정리·체크포인트: N01의 고정 convention, 판별 계산, 독립 검토 finding, schema 설계와 남은 수치오차 의무를 저장한다. 이론 계약의 완료를 확인한 뒤 C1에서 실제 validator/단위 구현을 시작한다.

## 코딩 연구 C1–C10

구현·시험의 실제 결과를 보존한다. 계획에 존재하는 test 이름과 실제 실행한 test를 구별한다.

### C1. 목표와 기준 결과

목표·기준 결과 설정: N01 R10의 고정 constants·units·supported scope를 구현 계약으로 읽고 기존 ns_units 및 stellar_background 상수를 기준으로 지정한다. 성능보다 의미론적 동일성과 오류 상태의 정확성을 수용 목표로 둔다.

### C2. 코드·수식·데이터 조사

코드·수식·데이터 조사: SI executable input, C20 MeV/fm^3 source, geometrized-km background, Hz mode output의 변환 지점을 전부 추적한다. 중복 상수와 implicit unit assumptions를 파일/함수별로 기록하고 실제 소비되는 경로부터 정리한다.

### C3. 알고리즘·수치 설계

알고리즘·수치기법 설계: 모든 핵심 numeric scalar에 explicit quantity name과 canonical units를 부여하고 경계에서만 변환하도록 설계한다. finite/positive/domain validation, result nullability, source/error/execution status enum의 상호일관성 규칙을 정의한다.

### C4. 구현 소유권과 병렬화

구현 계획·병렬화 설계: 단위 변환과 schema validator는 별도 작업으로 병렬화하되 shared result schema의 writer는 한 명으로 제한한다. 먼저 mathematical fixtures를 고정하고 그 다음 serialization 및 API adapters를 구현한다.

### C5. 실제 구현

코드 구현: 기존 constants/단위 모듈을 재사용하여 SI↔geom-km 변환과 request/result validators를 구현한다. 지원하지 않는 ell·closure·topology는 명시적 오류로 반환하고 Python 계산으로 조용히 우회하지 않는다. 이 단계의 request/result 파일은 의미론적 contract이며 N11의 공개 JSON Schema와 구분한다.

### C6. 소프트웨어 검증과 디버깅

소프트웨어 검증·디버깅: unit round trips, zero/overflow/NaN/Infinity, kg↔solar-mass convention, Hz↔rad/s 혼동, malformed result 및 serialization을 테스트한다. 정확한 검사 명령·기대값·exit code를 unit_and_contract_checks에 저장한다.

### C7. 물리·과학 검증

물리적·과학적 검증: 동일 analytic EOS/배경 상태를 old SI와 C20 geom 표현으로 계산해 dimensionless compactness·metric·Cowling RHS의 일치를 확인한다. DeltaP·central regularity·slow/rapid interface의 convention regression을 연결한다.

### C8. 정확도·비용 검증

수치 정확도·성능 검증: 변환 왕복과 endpoint 표현의 rounding 범위를 측정하고 representation choice가 root uncertainty보다 충분히 작음을 later solver checks로 넘긴다. 고정 float64에서 만족할 수 없는 extreme-value domain은 예외 범위로 명시한다. 준비 packet의 고정 16-case matrix를 실제 source units와 대조하여 specs/production/benchmark_matrix.json으로 확정한다; 새 case 추가나 목표 허용오차 변경은 현재 epoch에서 하지 않는다.

### C9. 독립 코드 검토

독립 코드 심사·개선: 코드의 field names·units·schema defaults가 물리 계약과 같은지 한 번 독립 검토한다. 특히 scientific absence와 numerical failure, unavailable uncertainty와 zero uncertainty가 혼동되는 출력을 교정한다.

### C10. 판정과 실행 인계

배포 판정·실행 인계: equation-to-code map, schemas, examples, 실제 unit/schema test 결과를 저장하고 N02와 background/mode 노드에 넘긴다. 아직 실행되지 않은 future tests와 downstream absolute-accuracy 의무는 NOT_RUN으로 유지한다.

## 종료·실패·재개

단위/부호/closure 불일치가 있으면 영향을 받는 식·코드 경로만 N01 안에서 최대 두 번 교정한다. 미해결 convention은 BLOCKED_SPEC으로 종료하여 해당 downstream 구현을 막는다. 새로운 물리 closure나 multipole을 해법으로 추가하지 않고 source·numerics·model-error 상태를 혼합하지 않는다.

한 개 node_record에 R/C 근거, 실제 명령·source/input/build identity, 모든 AC 상태, 누적 예산, 남은 최소 행동을 기록한다. 다른 노드가 필요한 새 요구는 기존 DAG 밖에 보존하고 현재 노드를 증식시키지 않는다.


---

# N02 — 기존 source EOS 상태·sampling의 native Fortran 완결

기존 smooth 및 한 개 sharp Maxwell jump source contracts의 p(h), epsilon(h), n(h), mu(h), dP/depsilon와 sampling-grid 생성을 Fortran이 소유하도록 이관한다. 이미 존재하는 native source-exact sound-speed 계산을 확장·재사용하며 Python은 입력 검증·배열 전달·결과 해석 및 명시적 독립 reference로 제한한다.

**선행:** N01 · **요구사항:** REQ-N02
**현재 상태:** NOT_STARTED · 미래 수용조건은 모두 NOT_RUN.
**자동 계산 상한:** CPU 7200 s, wall 14400 s, workers 2, 후보 3개.
**노드 내부 상한:** repair episode 1개/생산적 수정 최대 3회, 동일 blind retry 최대 1회, 기본 검토 R6/C9와 material risk 추가 검토 최대 1회.

## 입력과 산출물

경로는 대상 solver 저장소 root 기준이다. source는 고정 C20의 출발 파일, upstream은 선행 노드가 생성할 산출물이다. 선행 구현이 바꾼 source는 해당 upstream receipt의 새 commit/tree를 함께 소비한다.

| 종류 | 소유자 | 경로 |
|---|---|---|
| upstream | N01 | `docs/production/N01_PHYSICS_CONTRACT.md` |
| upstream | N00 | `artifacts/production/source_manifest.json` |
| source | C20 | `python_frontend/compose_eos/whole_crust.py` |
| source | C20 | `python_frontend/compose_eos/stellar_background.py` |
| source | C20 | `python_frontend/compose_eos/stellar_sharp.py` |
| source | C20 | `python_frontend/compose_eos/stellar_sharp_native.py` |
| source | C20 | `fortran_eos/src/compose_eos_cowling_source_exact.f90` |
| source | C20 | `python_frontend/compose_eos/stellar_cowling_native.py` |
| source | C20 | `data/eos_missing_data_recalc_20261119/artifacts/EOS_ALL_REQUESTED_SOURCE_LOCKED_NESTED_20261119.zip` |
| source | C20 | `python_frontend/tests/test_c20_native_tov_pchip.py` |
| upstream | N01 | `specs/production/units_and_observables.json` |

**생성할 산출물 — 현재 PLANNED_NOT_CREATED**

- `docs/production/N02_NATIVE_SOURCE_CONTRACT.md`
- `fortran_eos/src/compose_eos_source_state.f90`
- `fortran_eos/src/compose_eos_source_sampling.f90`
- `python_frontend/tests/production/test_native_source_state.py`
- `fortran_eos/tests/test_source_state_native.f90`
- `artifacts/production/eos_source_conformance.json`
- `artifacts/production/native_source_migration/`

**수정 소유 범위**

- `fortran_eos/src/compose_eos_cowling_source_exact.f90`
- `python_frontend/compose_eos/stellar_sharp_native.py`

## 수용조건

다음 명령·파일은 미래 구현 뒤 실행할 계약이다. 현재 준비 단계에서 실행한 것으로 읽지 않는다.

### AC-N02-01 — NOT_RUN

지원 contract의 surface polytrope·pressure-primary outer intervals·기존 causal bridge·upper Hermite pieces를 같은 원법칙으로 native 평가한다. smooth 0-jump와 sharp 1-jump 각각에서 phase/domain 선택이 명시적이고, p/epsilon/n 상태평가 및 source grid 생성에 Python numeric callback을 사용하지 않는다.

**검증:** Python 원 state/grid evaluator를 실패시키는 sentinel과 native-only end-to-end probe; 원 contract type별 analytic fixture 및 실제 M2/M3 fixture 비교. 새 EOS390 generator/model 재건은 검사 범위에 추가하지 않는다.

### AC-N02-02 — NOT_RUN

유한·지원 내부의 공통 contract states에서 p,epsilon,n,mu,dP/depsilon의 native-vs-independent-reference 차이를 quantity별 상대 scale와 near-zero absolute scale로 평가하여 사전 고정된 2e-10 relative 목표를 만족한다. 정밀도상 어려운 endpoint는 임의 floor로 은폐하지 않고 고정밀 reference와 endpoint series로 별도 판정한다.

**검증:** 고정밀 analytic oracle + read-only Python contract reference, 각 piece의 endpoints/one-sided nextafter/중간점/고정 seed grid; 오차 상한과 적용 domain을 conformance report에 보관.

### AC-N02-03 — NOT_RUN

각 smooth piece에서 epsilon+P>0, n>0, first-law/Euler identity, 0<dP/depsilon<=1의 지정 admissibility를 확인한다. h=0 vacuum endpoint와 Maxwell jump는 별도 규칙으로 처리하며 jump를 가로지르는 sound-speed 미분·보간은 실행하지 않는다.

**검증:** analytic identity와 고정밀 one-sided derivative 대조, gamma→1와 h→0 series, duplicate/descending/nonfinite knots, acausal/negative state, multiple-jump unsupported fixture의 native rejection tests.

### AC-N02-04 — NOT_RUN

original archive/closure/physical gates를 유지한 B09(M2 anchor)/B10(M3 anchor) 두 representative replay에서 frequency difference<=0.005 Hz, background relative difference<=2e-7의 기존 migration 기준과 selected mode status/identity를 보존한다. N00의 C20 anchor 결과를 재사용한다. raw candidate 변화는 원인과 불확실성을 기록하여 N06으로 넘기며 N06 완료를 N02의 선행조건으로 삼지 않는다. 전체 40-star replay는 N13에서 한 번 수행한다.

**검증:** C20 comparator와 native source migration comparator를 같은 source·setting·compiler에서 실행하고 전체 candidate/branch diff를 저장한다. 차이가 있으면 root-conditioning 노드에 연결할 exact cases와 기존/새 결과를 동시에 보존한다.

### AC-N02-05 — NOT_RUN

native source state가 프로세스별로 분리되고 native failure가 기존 native adapter에 구조화되어 전달된다. 1-process와 2-process에서 같은 request의 scientific payload가 동일하며 source admission 실패 때 Python numeric silent fallback이 발생하지 않는다.

**검증:** process-isolation fixture, native error injection, cold/mixed-EOS sequential reuse 및 process replay; independent Python reference 실행은 명시적 reference backend로만 표시.

## 이론 연구 R1–R10

순서대로 수행하고, 재사용 가능한 식·계산은 source identity와 전제를 확인한 뒤 인용한다. R10에서 C1의 입력을 고정한다.

### R1. 목표와 연구 계약

연구 목표·계약: C20에서 남은 source state와 sampling seam만 migration 대상으로 고정한다. 지원 topology는 기존 smooth 및 한 개 sharp Maxwell jump이며, 기존 원법칙을 바꾸거나 EOS390 모델·원 논문 복원 문제를 해결하는 일은 이 노드에 추가하지 않는다.

### R2. 원전·기존 근거 재사용

문헌조사·기존 성과 재사용: whole_crust의 surface/outer/bridge/upper contract와 native source_exact의 이미 구현된 sound-speed 법칙을 읽는다. source-locked M2/M3 archive 및 과거 closure audit를 재사용하고 새 interpolant가 아니라 기존 piece law의 계산식 확장을 우선한다.

### R3. 전제와 주장 정합성

주장·전제 정합성 검토: source state의 n,p,epsilon,mu와 h=ln(mu/mu_surface)의 의미를 N01과 대조한다. smooth endpoint, within-phase derivative knot, Maxwell low/high pair를 구별하고 도메인 밖 extrapolation·density-jump smoothing·abundance fabrication을 허용하지 않는 입력 계약을 만든다.

### R4. 유한 후보 탐색

발산적 가설·모델 탐색: 기존 Fortran source_exact 확장, 별도 immutable source-state module, 기존 Python sampling 보존+native batch evaluation의 세 구현 형태까지만 비교한다. 최종 선택은 native state와 grid를 모두 완결할 수 있고 기존 EOS법칙을 가장 적게 복제하는 구조로 수렴한다.

### R5. 구성적 유도와 증명

구성적 수학 유도·증명: surface P=K n^gamma, epsilon=a n+P/(gamma-1), mu=a+gamma P/[(gamma-1)n], outer first-law integral, bridge 및 upper P(mu)에서 n=dP/dmu·epsilon=mu n-P·dP/depsilon=n/[mu dn/dmu]를 유도한다. gamma→1, h→0, 작은 exponential argument의 안정한 series와 Maxwell 양측의 동일 P,mu·서로 다른 n,epsilon 조건을 계산식으로 정리한다.

### R6. 독립 검증과 심사

독립 검증·적대적 심사: piece별 차원·미분·정적 admissibility와 source endpoint 선택을 독립 검토한다. causal bridge가 지원하는 전제, zero-density endpoint, jump onset 및 phase label 변경에 대한 반례를 검토하고 엄밀하지 않은 sampled checks를 전구간 정리로 서술하지 않는다.

### R7. 판별 계산

판별 검증·경량 계산: 각 piece의 analytic/high-precision 상태값, h→0·gamma→1 limit, one-sided Maxwell states를 소수의 고정 사례에서 계산한다. finite differences는 jump에서 사용하지 않고 smooth interior에서만 analytic derivative의 판별 보조로 사용한다.

### R8. 과학적 결과 판정

과학적 결과 판정: native 이관에 필요한 formula와 stable evaluation branch를 확정하고 유효 domain 및 unresolved endpoint를 명시한다. source EOS fidelity가 미해결인 모델도 그 declared contract에 대한 계산 정확성과 별도로 기록한다.

### R9. 계산·구현 계약

이론 정식화·계산 연결: batch evaluate(h,phase_side)와 source-grid 생성의 입력배열 layout·integer phase code·domain/status·units·analytic limits를 Fortran C ABI 계약으로 변환한다. independent Python oracle와 production backend의 역할을 명시하고 expected-output fixtures를 고정한다.

### R10. 연구 정리와 인계

연구 정리·체크포인트: piece별 유도·고정밀 reference·admissibility 조건·선택된 native 구조와 validation matrix를 저장한다. 이론 단계가 마무리된 뒤 C1을 시작하며 새 물리 model을 찾는 경로로 자동 확장하지 않는다.

## 코딩 연구 C1–C10

구현·시험의 실제 결과를 보존한다. 계획에 존재하는 test 이름과 실제 실행한 test를 구별한다.

### C1. 목표와 기준 결과

목표·기준 결과 설정: N02 R10 계약, C20 exact commit, original source SHA, 기존 p/epsilon/n/grid 소비자를 baseline으로 고정한다. source identity·phase semantics·기존 scientific decisions 보존을 구현 목표로 명시한다.

### C2. 코드·수식·데이터 조사

코드·수식·데이터 조사: ContractEnthalpyEOS.state_at_enthalpy, SharpContractEnthalpyEOS.state_at_enthalpy, _one_phase_grid와 solve_sharp_background_native의 Python thermodynamics loop를 추적한다. 기존 compose_eos_cowling_source_exact와 공유할 coefficient representation을 찾아 복제 대신 단일 native 계산 경로로 연결한다.

### C3. 알고리즘·수치 설계

알고리즘·수치기법 설계: binary-search interval selection, stable expm1/log1p/series, immutable source coefficients, monotone grid와 exact phase endpoints를 설계한다. setup 비용 O(N), 조회 O(log N) 또는 정렬 batch O(N+Q), 출력 O(Q)를 명시하고 범위를 벗어난 query는 native status로 거부한다.

### C4. 구현 소유권과 병렬화

구현 계획·병렬화 설계: native piece evaluator와 Python thin adapter/oracle tests는 병렬화할 수 있으나 ABI와 coefficient ownership은 먼저 고정한다. setup/compile는 serial, independent EOS requests는 최대 두 OS 프로세스로 수행하며 DVODE COMMON 상태를 thread로 공유하지 않는다.

### C5. 실제 구현

코드 구현: 기존 source_exact를 재사용해 complete native p/epsilon/n/mu/cs2 state와 one-sided source-grid 생성을 구현하고 TOV/Cowling 소비자를 연결한다. Python 수치평가를 production path에서 제거하되 명시적 reference backend로 보존하고 native failure의 fallback은 만들지 않는다.

### C6. 소프트웨어 검증과 디버깅

소프트웨어 검증·디버깅: analytic piece fixtures, 실제 archive fixtures, malformed coefficients, nonfinite h, unsupported multiple jumps, zero-length batches, unordered repeated queries, state reload를 테스트한다. Python evaluators를 sentinel로 막아 native-only seam을 증명하고 bounds/FP-trap build의 실패를 보존한다.

### C7. 물리·과학 검증

물리적·과학적 검증: first-law/Euler·causality·positive enthalpy를 각 smooth piece에서 검산하고 Maxwell 양측 P,mu 연속성 및 n,epsilon 불연속 보존을 확인한다. h=0 endpoint는 vacuum special case로 다루며 local phase derivative를 jump의 effective slope로 바꾸지 않는다.

### C8. 정확도·비용 검증

수치 정확도·성능 검증: 사전 고정한 reference grid에서 상태/derivative 차이와 source sampling refinement를 측정하고 M2/M3 baseline migration을 실행한다. existing frequency/background tolerances·selected mode status를 대조하고 raw-candidate 변경을 conditioning 사례로 보존하며 같은 정확도에서 원 state-evaluation 비용도 보고한다. replay는 B09/B10 두 anchor로 제한하고 N00 baseline을 재사용한다. raw diagnostic sensitivity는 N06 의무로 기록하며 그 해결을 N02에 숨은 선행 의존성으로 넣지 않는다.

### C9. 독립 코드 검토

독립 코드 심사·개선: native formulas와 ABI, source provenance, phase-side selection, state lifecycle, negative controls를 한 번 독립 검토한다. 실제 결함을 원인에 맞게 교정하고 변경된 의존성만 다시 검증하여 반복 전체 audit를 피한다.

### C10. 판정과 실행 인계

배포 판정·실행 인계: native source evaluator·sampling·thin adapter의 구현 및 검증 상태를 판정하고 EOS conformance record를 background/mode 노드에 넘긴다. 실패한 original cases와 미해결 raw-candidate sensitivity를 그대로 남기며, 생산 계산의 Fortran ownership 및 남은 scope를 정확히 보고한다.

## 종료·실패·재개

최대 세 implementation 후보만 비교하고 선택 뒤에는 N02 내부에서 최대 두 번의 원인 특정 repair를 허용한다. 잘못된 source법칙은 INVALID_SOURCE, topology 밖 입력은 UNSUPPORTED_TOPOLOGY, environment 실패는 BLOCKED_ENV, state accuracy 실패는 NUMERICAL_NONCONVERGENCE로 기록한다. native 실패를 Python silent fallback·원래 gate 완화·새 EOS 재건 노드 추가로 해결하지 않는다. 원래 한 jump/smooth domain의 미완결은 제한 범위를 표시하고 downstream 수용을 막는다.

한 개 node_record에 R/C 근거, 실제 명령·source/input/build identity, 모든 AC 상태, 누적 예산, 남은 최소 행동을 기록한다. 다른 노드가 필요한 새 요구는 기존 DAG 밖에 보존하고 현재 노드를 증식시키지 않는다.


---

# N03 — TOV 중심·유한 압력 표면·phase event를 닫은 배경 solver

N02 EOS 계약을 소비하는 기존 native TOV/PCHIP 경로를 유지하면서 중심 시작오차, 유한 pressure/enthalpy cutoff, metric 시간 정규화와 sharp phase event의 수치·물리적 의미를 하나의 검증 가능한 background 계약으로 닫는다.

**선행:** N02 · **요구사항:** REQ-N03
**현재 상태:** NOT_STARTED · 미래 수용조건은 모두 NOT_RUN.
**자동 계산 상한:** CPU 3600 s, wall 7200 s, workers 2, 후보 2개.
**노드 내부 상한:** repair episode 1개/생산적 수정 최대 3회, 동일 blind retry 최대 1회, 기본 검토 R6/C9와 material risk 추가 검토 최대 1회.

## 입력과 산출물

경로는 대상 solver 저장소 root 기준이다. source는 고정 C20의 출발 파일, upstream은 선행 노드가 생성할 산출물이다. 선행 구현이 바꾼 source는 해당 upstream receipt의 새 commit/tree를 함께 소비한다.

| 종류 | 소유자 | 경로 |
|---|---|---|
| source | C20 | `python_frontend/compose_eos/stellar_background.py` |
| source | C20 | `python_frontend/compose_eos/stellar_sharp.py` |
| source | C20 | `python_frontend/compose_eos/stellar_cowling_tov_native.py` |
| source | C20 | `fortran_eos/src/compose_eos_cowling_tov_dvode.f90` |
| source | C20 | `fortran_eos/src/compose_eos_cowling_tov_geometry.f90` |
| source | C20 | `docs/COWLING_C20_NATIVE_TOV_PCHIP_20261123.md` |
| upstream | N02 | `docs/production/N02_NATIVE_SOURCE_CONTRACT.md` |
| upstream | N02 | `artifacts/production/eos_source_conformance.json` |
| upstream | N01 | `docs/production/N01_PHYSICS_CONTRACT.md` |

**생성할 산출물 — 현재 PLANNED_NOT_CREATED**

- `docs/production/N03_TOV_SPEC.md`
- `python_frontend/tests/production/test_tov_contract.py`
- `artifacts/production/N03/background_refinement.json`
- `artifacts/production/N03/phase_events.json`

**수정 소유 범위**

- `fortran_eos/src/compose_eos_cowling_tov_dvode.f90`
- `fortran_eos/src/compose_eos_cowling_tov_geometry.f90`
- `python_frontend/compose_eos/stellar_cowling_tov_native.py`

## 수용조건

다음 명령·파일은 미래 구현 뒤 실행할 계약이다. 현재 준비 단계에서 실행한 것으로 읽지 않는다.

### AC-N03-01 — NOT_RUN

C20의 km-geometric native 경로와 legacy SI 경로의 epsilon·P·m·omega 의미 및 변환식을 식별하고, 동일 analytic EOS의 M,R,Phi(r),compactness를 같은 물리 단위에서 비교한다. 2e-7 background comparator는 과거 migration 기준이며 별도 참값오차 보장으로 표기하지 않는다.

**검증:** python -m pytest -q python_frontend/tests/production/test_tov_contract.py -k units

### AC-N03-02 — NOT_RUN

중심 power series와 3개 r0에서 M,R 및 내부 상태의 안정성을 확인한다. analytic smooth fixture의 M,R relative target 1e-6은 신규 제안값으로 사전 고정하며 미달 시 원인과 미완료를 보고한다.

**검증:** python -m pytest -q python_frontend/tests/production/test_tov_contract.py -k center; artifacts/production/N03/background_refinement.json 확인

### AC-N03-03 — NOT_RUN

기존 finite positive surface_h/Pcut를 그대로 기록하고, 이를 P=0 vacuum 표면으로 바꾸지 않는다. 낮은 cutoff 비교가 EOS 지원범위 안에서 가능한 경우 3수준 M,R 변화량을 보고하며 불가능하면 finite-cutoff release 범위를 명시한다.

**검증:** python -m pytest -q python_frontend/tests/production/test_tov_contract.py -k surface

### AC-N03-04 — NOT_RUN

one-Maxwell event에서 P,r,m,Phi의 연속성, epsilon의 명시된 jump, high/low side lookup 및 phase-local derivative를 검증한다. 적분 domain 이탈·horizon 접근·지원 없는 EOS query는 성공값을 반환하지 않는다.

**검증:** python -m pytest -q python_frontend/tests/production/test_tov_contract.py -k 'phase or invalid'

## 이론 연구 R1–R10

순서대로 수행하고, 재사용 가능한 식·계산은 source identity와 전제를 확인한 뒤 인용한다. R10에서 C1의 입력을 고정한다.

### R1. 목표와 연구 계약

N02의 epsilon(P),d epsilon/dP,phase labels,endpoint 계약과 C20의 TOV rtol=3e-10,atol=3e-11,surface_h=3e-8 기록을 읽는다. 이번 의무를 background 정확도·표면 의미·event 위치로 한정하고 EOS 재생성은 포함하지 않는다.

### R2. 원전·기존 근거 재사용

기존 TOV 원전과 Lindblom–Indik PRD86 084003의 enthalpy 방정식을 대조한다. H=integral dP/(epsilon+P)와 specific enthalpy의 구별, H'=-Phi'를 equation ledger에 남긴다.

### R3. 전제와 주장 정합성

legacy SI dm/dr=4pi r²epsilon/c²와 C20 geometric-km dm_g/dr=4pi r²epsilon_g를 변환표로 연결한다. source MeV/fm³→km^-2 conversion과 물리 M_sun 환산 상수를 한 곳에 고정한다.

### R4. 유한 후보 탐색

기존 enthalpy/DVODE를 주 경로로 유지한다. 남은 중심 또는 event 오차를 판별할 때만 독립 r-coordinate adaptive integration 한 가지를 비교하며 두 production backends 의무를 만들지 않는다.

### R5. 구성적 유도와 증명

m=4pi epsilon_c r³/(3c²)+O(r⁵), Phi'=a r+O(r³), P=Pc−(epsilon_c+Pc)a r²/2+O(r⁴)를 유도한다. finite cutoff에서 Phi=.5log(1−2M/R)−H+H_surface가 사용하는 인공 경계 convention을 명시한다.

### R6. 독립 검증과 심사

H→0, r→0, 작은 compactness 및 Maxwell event의 one-sided limit을 검토한다. finite Pcut의 Schwarzschild 시간 normalization은 truncated-model convention이며 실제 P=0 vacuum matching과 같다는 주장을 하지 않는다.

### R7. 판별 계산

constant-energy-density analytic TOV와 smooth polytrope에 대해 r0·TOV tolerance·cutoff를 각각 변화시키는 최소 판별 행렬을 정한다. source EOS 지원범위를 벗어나는 낮은 압력 시험은 외삽하지 않는다.

### R8. 과학적 결과 판정

관측된 background drift를 center truncation, ODE, interpolation,phase event 또는 finite-surface model effect로 분류한다. 한 축의 nonmonotone 변화만으로 수렴차수나 total error bound를 선언하지 않는다.

### R9. 계산·구현 계약

TOVState가 r,m,P,epsilon,Phi,Lambda,Phi',phase_side,surface_definition 및 유효상태를 반환하도록 식→API 계약을 작성한다. accepted numerical result와 unsupported input의 타입을 분리한다.

### R10. 연구 정리와 인계

선택한 초기식·표면 convention·phase 처리와 허용된 fixture 범위를 잠근다. 미해결 오차는 N03 안의 obligation으로 남기며 N04는 유효하게 검증된 background subset만 소비한다.

## 코딩 연구 C1–C10

구현·시험의 실제 결과를 보존한다. 계획에 존재하는 test 이름과 실제 실행한 test를 구별한다.

### C1. 목표와 기준 결과

exact source identity와 실제 build/compiler 가용성을 기록하고 existing TOV tests의 실행 명령을 확인한다. 현재처럼 gfortran이 없으면 native 실행은 BLOCKED 환경 상태로 남기고 검증된 과거 receipt와 혼동하지 않는다.

### C2. 코드·수식·데이터 조사

stellar_background/stellar_sharp에서 native TOV와 native TOV geometry로 이어지는 호출 경로를 추적한다. phase 선택이 interpolation 전에 이루어지는지와 EOS-side/geometry-side 선택의 구별을 검사한다.

### C3. 알고리즘·수치 설계

center initialization·enthalpy event·endpoint query의 오차 경로를 설계한다. TOV discretization과 PCHIP geometry sampling을 독립 control로 노출하고 phase boundary를 넘어 polynomial을 만들지 않는다.

### C4. 구현 소유권과 병렬화

N02를 유일 선행 구현 의존성으로 둔다. smooth analytic fixture와 기존 source one-jump fixture 검증은 분리 실행하고 DVODE 호출은 process isolation/기존 lock 규약을 따른다.

### C5. 실제 구현

관측된 누락에 한해 중심 correction·event-side 처리·surface metadata와 typed failures를 구현한다. source EOS bytes와 기존 numerical tolerances를 보존하고 호환 계산 경로가 필요하면 명시적인 compatibility option으로 둔다.

### C6. 소프트웨어 검증과 디버깅

unit roundtrip,weak-field log1p,event endpoint query,zero/invalid compactness 및 EOS domain 초과의 계약검사를 실행한다. native code가 빌드되지 않은 상태에서 Python import 성공을 native PASS로 기록하지 않는다.

### C7. 물리·과학 검증

analytic constant-density TOV의 m,P,Phi와 독립 물리 단위로 비교하고 m'>0,P'<0 및 metric matching convention을 확인한다. test-only incompressible EOS를 causal production EOS로 입장시키지 않는다.

### C8. 정확도·비용 검증

r0 세 값,TOV tolerance 세 값,허용되는 cutoff 세 값의 1축 sensitivity를 측정하고 지배 오차만 결합한다. source landmark를 pin한 비균일 coarsening에 Richardson 차수를 강제하지 않는다.

### C9. 독립 코드 검토

한 번의 독립 검토로 energy-density convention,finite-surface 해석,phase-side selection을 확인한다. 실제 defect를 수정한 범위만 재검증하고 변하지 않은 EOS admission을 재심사하지 않는다.

### C10. 판정과 실행 인계

명령·환경·source hashes·오차 관측·지원범위와 실패 receipt를 N03 artifacts에 저장한다. 과거 migration replay와 새 background accuracy evidence를 별도 표로 인계하고 N04에 유효 background API를 전달한다.

## 종료·실패·재개

이론·단위 오류는 식 계약을 교정하고 해당 fixture만 재실행한다. source domain 또는 finite surface 지원이 부족하면 그 입력을 BLOCKED_INPUT으로 남기며 외삽·Pcut 재정의로 통과시키지 않는다. compiler 부재는 BLOCKED_ENVIRONMENT이며 독립 Python/문서 준비는 계속한다. 동일 실패의 맹목 재시도는 1회 이하이며 node 또는 수용항목을 자동 추가하지 않는다.

한 개 node_record에 R/C 근거, 실제 명령·source/input/build identity, 모든 AC 상태, 누적 예산, 남은 최소 행동을 기록한다. 다른 노드가 필요한 새 요구는 기존 DAG 밖에 보존하고 현재 노드를 증식시키지 않는다.


---

# N04 — Cowling operator·정칙성·경계·norm의 의미론적 계약

기존 Gamma1=Gamma_eq,ell=2 Cowling 경로의 equation-to-code 추적을 닫고 중심 근사·유한 cutoff 자유표면·시간 normalization·eigenfunction scale·mode norm을 실제 구현과 일치시킨다.

**선행:** N03 · **요구사항:** REQ-N04
**현재 상태:** NOT_STARTED · 미래 수용조건은 모두 NOT_RUN.
**자동 계산 상한:** CPU 3600 s, wall 7200 s, workers 2, 후보 2개.
**노드 내부 상한:** repair episode 1개/생산적 수정 최대 3회, 동일 blind retry 최대 1회, 기본 검토 R6/C9와 material risk 추가 검토 최대 1회.

## 입력과 산출물

경로는 대상 solver 저장소 root 기준이다. source는 고정 C20의 출발 파일, upstream은 선행 노드가 생성할 산출물이다. 선행 구현이 바꾼 source는 해당 upstream receipt의 새 commit/tree를 함께 소비한다.

| 종류 | 소유자 | 경로 |
|---|---|---|
| source | C20 | `python_frontend/compose_eos/stellar_cowling.py` |
| source | C20 | `python_frontend/compose_eos/stellar_cowling_native.py` |
| source | C20 | `fortran_eos/src/compose_eos_cowling_dvode.f90` |
| source | C20 | `fortran_eos/src/compose_eos_cowling_source_exact.f90` |
| source | C20 | `fortran_eos/src/compose_eos_cowling_mode_overlap.f90` |
| source | C20 | `oscillation_source/calculation/src/physics/ns_cowling.f90` |
| source | C20 | `oscillation_source/calculation/src/physics/ns_surface_residual.f90` |
| upstream | N03 | `docs/production/N03_TOV_SPEC.md` |
| upstream | N03 | `artifacts/production/N03/background_refinement.json` |

**생성할 산출물 — 현재 PLANNED_NOT_CREATED**

- `docs/production/N04_COWLING_OPERATOR_SPEC.md`
- `python_frontend/tests/production/test_cowling_operator_contract.py`
- `artifacts/production/N04/equation_map.json`
- `artifacts/production/N04/center_boundary_checks.json`

**수정 소유 범위**

- `fortran_eos/src/compose_eos_cowling_dvode.f90`
- `fortran_eos/src/compose_eos_cowling_source_exact.f90`

## 수용조건

다음 명령·파일은 미래 구현 뒤 실행할 계약이다. 현재 준비 단계에서 실행한 것으로 읽지 않는다.

### AC-N04-01 — NOT_RUN

W,V와 scaled w=W/r^(ell+1),v=V/r^ell의 정확한 변환 및 physical frequency omega=2pi f를 SI/km 경로 양쪽에서 검증한다. source Gamma1=Gamma_eq를 유지하고 buoyancy/full-GR damping을 추가 주장하지 않는다.

**검증:** python -m pytest -q python_frontend/tests/production/test_cowling_operator_contract.py -k 'equation or units'

### AC-N04-02 — NOT_RUN

center leading relation w0=−ell v0와 다음 r² correction의 analytic residual을 확인하고, 기존 leading-only 초기화의 r0 dependence를 측정한다. correction 채택은 실제 f/p1 안정성 개선에 근거한다.

**검증:** python -m pytest -q python_frontend/tests/production/test_cowling_operator_contract.py -k center

### AC-N04-03 — NOT_RUN

Delta P=0의 finite-cutoff boundary,정규화 matching determinant 및 full-state join mismatch가 같은 eigenproblem을 표현한다. C20 determinant/join 1e-5는 유지하며,term cancellation 또는 amplitude underflow가 성공으로 반환되지 않는다.

**검증:** python -m pytest -q python_frontend/tests/production/test_cowling_operator_contract.py -k 'boundary or amplitude'

### AC-N04-04 — NOT_RUN

kinetic overlap에서 displacement 변수·redshift·proper volume·positive weight 및 dimensionless normalization의 의미를 유도하고 기존 code와 대조한다. arbitrary normalization/sign 및 Phi→Phi+delta,omega→exp(delta)omega의 algebraic invariance를 확인한다.

**검증:** python -m pytest -q python_frontend/tests/production/test_cowling_operator_contract.py -k 'norm or shift'

## 이론 연구 R1–R10

순서대로 수행하고, 재사용 가능한 식·계산은 source identity와 전제를 확인한 뒤 인용한다. R10에서 C1의 입력을 고정한다.

### R1. 목표와 연구 계약

N03의 유효 background와 C20의 equilibrium barotrope,ell=2,f/p1 목표를 고정한다. public ell>=2 API 존재와 출하 검증범위를 구별하고 mode finder의 전체 spectrum completeness는 이 node의 주장이 아니다.

### R2. 원전·기존 근거 재사용

Doneva–Yazadjiev PRD85 124023의 sigma=0 limit 및 Li et al. arXiv:2206.09407 eqs15–19를 원전으로 대조한다. TOV Phi가 temporal potential의 절반이라는 표기와 exp(i omega t) 부호를 기록한다.

### R3. 전제와 주장 정합성

xi^r=e^-Lambda W Y/r²와 angular displacement로 W[L³],V[L²]를 정의한다. d epsilon/dP=c²/c_s²,omega_g=2pi f/c를 code chi와 native source sound speed의 의미에 연결한다.

### R4. 유한 후보 탐색

기존 scaled two-variable operator와 signed two-sided determinant를 주 경로로 유지한다. 중심 cancellation이 실제 지배 오차일 때만 higher-order startup 또는 equivalent flux variable 한 가지를 비교한다.

### R5. 구성적 유도와 증명

W'=q[omega_g²r²e^(Lambda−2Phi)V+Phi'W]−ell(ell+1)e^Lambda V,V'=2Phi'V−e^Lambda W/r²를 scaled 식으로 옮긴다. w2,v2의 2x2 center correction과 Delta P boundary를 직접 유도한다.

### R6. 독립 검증과 심사

center에서 singular terms가 w0=−ell v0로 상쇄되는지,표면에서 q의 발산과 finite cutoff가 어떻게 작동하는지 검토한다. Delta P와 delta P,local frequency와 infinity frequency의 혼동을 반례로 검사한다.

### R7. 판별 계산

동일한 physical state의 SI/km RHS,amplitude 부호·배율,metric constant shift를 판별 검사로 설계한다. 기존 kinetic overlap의 weight를 independent displacement expression과 비교하고 실제 norm convention을 확정한다.

### R8. 과학적 결과 판정

operator 동치·center approximation·boundary model error·norm semantics를 서로 다른 결론으로 판정한다. 낮은 determinant 하나가 주파수 정확도나 physical mode identity를 보장한다는 주장을 제거한다.

### R9. 계산·구현 계약

equation id→함수→state field→단위→validation case mapping을 작성한다. invalid cs2,nonfinite frequency,zero norm,unsupported closure가 typed 실패로 전달되는 계산 계약을 확정한다.

### R10. 연구 정리와 인계

N04에서 확정한 식·초기조건·표면·norm과 확인되지 않은 한계를 보존한다. N05에는 동일 scaled state와 Delta P 의미를,mode-search node에는 signed normalized residual 계약을 전달한다.

## 코딩 연구 C1–C10

구현·시험의 실제 결과를 보존한다. 계획에 존재하는 test 이름과 실제 실행한 test를 구별한다.

### C1. 목표와 기준 결과

native/legacy/reference operator 파일 identity와 실제 호출자·tests를 확인한다. C20 source path와 legacy oscillation_source path를 같은 단위의 함수로 가정하지 않고 각각의 adapter 경계를 기록한다.

### C2. 코드·수식·데이터 조사

stellar_cowling.scaled_rhs_radius→native source RHS→matching determinant→profile/overlap까지 값을 추적한다. W 정규화 뒤 V_km_inverse의 저장 의미와 downstream 소비자를 검사한다.

### C3. 알고리즘·수치 설계

positive chi,regularized center,phase-local derivatives 및 stable vector normalization을 구현 설계에 반영한다. 새 norm을 선택할 경우 기존 tracking threshold를 그대로 재해석하지 말고 transformation의 효과를 계량한다.

### C4. 구현 소유권과 병렬화

N03의 승인된 background fixture만 소비하고 independent algebra/units 검사를 native build와 병렬 준비한다. native DVODE는 같은 process에서 thread 병렬화하지 않는다.

### C5. 실제 구현

관측된 식/단위/정규화 결함만 수정하고 필요하면 O(r²) center startup을 추가한다. source EOS law,finite cutoff convention,ell=2 release scope와 기존 rejection 기록을 보존한다.

### C6. 소프트웨어 검증과 디버깅

RHS mapping,finite/nonfinite inputs,amplitude roundtrip,overflow/underflow,center cancellation 및 serialization 단위검사를 실행한다. 반복된 동일 구현식을 expected output으로 복사하지 않고 독립 analytic 사례를 사용한다.

### C7. 물리·과학 검증

Newtonian Cowling incompressible limit omega²=ell GM/R³와 metric-shift algebra를 확인한다. full-gravity Kelvin 식을 Cowling oracle로 쓰지 않으며 g-mode나 damping에 대한 확장 해석을 금지한다.

### C8. 정확도·비용 검증

center radius·matching location·surface cutoff·profile sampling을 분리 변화시켜 f/p1와 norm의 sensitivity를 기록한다. 이미 검증된 background 오차는 재사용하고 N03 전체를 반복하지 않는다.

### C9. 독립 코드 검토

한 번의 독립 검토로 가장 위험한 c factors,center correction,surface Delta P,norm weight를 읽는다. actual defect가 없으면 리뷰를 닫고 root search/conditioning 단계로 이동한다.

### C10. 판정과 실행 인계

equation_map,실행 명령,unit/norm checks,수정 diff 및 유효범위를 인계한다. residual contract의 구현 검증과 benchmark frequency 정확도를 분리 표기하고 남은 mode accuracy는 N08 및 통합 검증으로 연결한다.

## 종료·실패·재개

식·단위·closure 불일치는 N04 내부에서 교정하며 검증된 다른 solver 경로를 폐기하지 않는다. small residual만으로 통과하지 않고 zero/underflow norm은 typed numerical failure로 처리한다. center/표면 문제에 최대 두 구현 후보만 사용하고 unresolved 문제는 같은 node obligation으로 남긴다.

한 개 node_record에 R/C 근거, 실제 명령·source/input/build identity, 모든 AC 상태, 누적 예산, 남은 최소 행동을 기록한다. 다른 노드가 필요한 새 요구는 기존 DAG 밖에 보존하고 현재 노드를 증식시키지 않는다.


---

# N05 — 한 개 sharp Maxwell interface의 slow/rapid conditional release

기존 one-Maxwell slow/rapid 전송 법칙을 no-surface-layer 가정 아래 원전·직접 대수·phase-local 수치검사로 닫고 smooth core와 분리된 명시적 생산지원 tier를 만든다.

**선행:** N04 · **요구사항:** REQ-N05
**현재 상태:** NOT_STARTED · 미래 수용조건은 모두 NOT_RUN.
**자동 계산 상한:** CPU 7200 s, wall 14400 s, workers 2, 후보 2개.
**노드 내부 상한:** repair episode 1개/생산적 수정 최대 3회, 동일 blind retry 최대 1회, 기본 검토 R6/C9와 material risk 추가 검토 최대 1회.

## 입력과 산출물

경로는 대상 solver 저장소 root 기준이다. source는 고정 C20의 출발 파일, upstream은 선행 노드가 생성할 산출물이다. 선행 구현이 바꾼 source는 해당 upstream receipt의 새 commit/tree를 함께 소비한다.

| 종류 | 소유자 | 경로 |
|---|---|---|
| source | C20 | `python_frontend/compose_eos/stellar_sharp.py` |
| source | C20 | `python_frontend/compose_eos/stellar_sharp_native.py` |
| source | C20 | `python_frontend/compose_eos/stellar_sharp_certified.py` |
| source | C20 | `fortran_eos/src/compose_eos_cowling_sharp_root.f90` |
| source | C20 | `fortran_eos/src/compose_eos_cowling_sharp_source_root.f90` |
| source | C20 | `docs/COWLING_FORTRAN_SOURCE_EXACT_SHARP_ROOT_C12_20261121.md` |
| source | C20 | `docs/COWLING_C17_EXTENDED_MAXWELL_MODE_BRANCH_20261122.md` |
| upstream | N04 | `docs/production/N04_COWLING_OPERATOR_SPEC.md` |
| upstream | N03 | `artifacts/production/N03/phase_events.json` |

**생성할 산출물 — 현재 PLANNED_NOT_CREATED**

- `docs/production/N05_MAXWELL_INTERFACE_SPEC.md`
- `python_frontend/tests/production/test_maxwell_interface_contract.py`
- `artifacts/production/N05/transfer_checks.json`
- `artifacts/production/N05/sharp_release_matrix.json`

**수정 소유 범위**

- `fortran_eos/src/compose_eos_cowling_sharp_root.f90`
- `fortran_eos/src/compose_eos_cowling_sharp_source_root.f90`
- `python_frontend/compose_eos/stellar_sharp_native.py`

## 수용조건

다음 명령·파일은 미래 구현 뒤 실행할 계약이다. 현재 준비 단계에서 실행한 것으로 읽지 않는다.

### AC-N05-01 — NOT_RUN

Tonetto–Lugones 2020 nonradial junction 조건을 current scaled variables에 번역한다. slow [w]=[Delta P]=0,rapid [v]=[Delta P]=0 및 no-surface-layer·limiting conversion timescale 가정을 문서화한다.

**검증:** docs/production/N05_MAXWELL_INTERFACE_SPEC.md의 원전 equation map 및 독립 대수 검산

### AC-N05-02 — NOT_RUN

transfer의 source/target inverse,zero-jump limit,traction 및 kinematic invariants를 검증한다. well-conditioned scaled fixtures의 1e-11 relative residual은 신규 제안값이며 small-omega ill-conditioning에서는 불확실성/실패를 명시한다.

**검증:** python -m pytest -q python_frontend/tests/production/test_maxwell_interface_contract.py -k 'transfer or inverse or zero_jump'

### AC-N05-03 — NOT_RUN

기존 M2 Maxwell/rapid 및 M3 CSS/slow source-locked 사례에서 interface-side routing과 source derivative knot restarts를 유지한다. jump를 가로지르는 interpolation·평균 sound speed·묵시적 conversion default가 없다.

**검증:** python -m pytest -q python_frontend/tests/production/test_maxwell_interface_contract.py -k routing

### AC-N05-04 — NOT_RUN

one-jump tier의 허용 모델·conversion·finite cutoff·mode family·검증된 parameter 범위와 unresolved count를 출력한다. 기존 f/p1 rejection 기록을 보존한다. smooth 부분성과는 기록할 수 있으나 전체 production-v1 성공은 검증된 smooth와 기존 sharp endpoint 두 경로를 모두 요구한다.

**검증:** artifacts/production/N05/sharp_release_matrix.json과 기존 branch decision 비교

## 이론 연구 R1–R10

순서대로 수행하고, 재사용 가능한 식·계산은 source identity와 전제를 확인한 뒤 인용한다. R10에서 C1의 입력을 고정한다.

### R1. 목표와 연구 계약

N04의 scaled state,Delta P,norm과 기존 one-Maxwell M2/M3 과학 목표를 입력으로 고정한다. 이 node는 기존 interface를 생산지원하기 위한 검증이며 phase-transition EOS 생성 또는 intermediate kinetics 연구를 포함하지 않는다.

### R2. 원전·기존 근거 재사용

Tonetto–Lugones arXiv:2003.01259 Sec.III eqs32–42에서 nonradial slow/rapid 조건을 확인한다. full-GR 원전의 metric continuity가 Cowling/no-surface-layer limit에서 어떻게 유지되는지 표기한다.

### R3. 전제와 주장 정합성

interface r,P,Phi,Lambda,Phi'의 공유값과 양쪽 epsilon,enthalpy density를 정의한다. phase side는 'source/target'와 'high/low'를 구별하고 outward/inward integration에서 orientation을 명시한다.

### R4. 유한 후보 탐색

기존 analytic 2x2 transfer를 기준으로 둔다. 작은 omega에서 B/A가 커지는 conditioning만 별도 flux/traction variable 표현 한 가지로 판별하며 물리 conversion law 후보를 늘리지 않는다.

### R5. 구성적 유도와 증명

A=omega_g²exp(Lambda−2Phi)r,B=Phi',q=(epsilon_s+P)/(epsilon_t+P)로 slow (w,qv+(q−1)Bw/A),rapid (qw+(q−1)Av/B,v)를 유도한다. Delta P continuity와 [xi^r−Delta P/P']=0의 rapid 동치를 직접 보인다.

### R6. 독립 검증과 심사

q→1,source↔target reversal,omega→0 및 interface가 중심/표면 가까이 이동하는 한계를 검사한다. finite positive frequencies의 f/p1 범위와 zero-frequency degeneracy를 구별하고 bounded test 실패를 물리 no-go로 바꾸지 않는다.

### R7. 판별 계산

hand-computable transfer pair와 jump가 0에 접근하는 fixture를 만든다. roundtrip·traction·kinematic 불변량 및 같은 source star의 Python/native one-sided mapping을 비교할 판별량을 정한다.

### R8. 과학적 결과 판정

transfer law의 대수 검증,EOS source admission,interface 위치오차,mode branch identity를 따로 판정한다. slow/rapid 선택에 따른 주파수 차이를 수치오차와 혼합하지 않는다.

### R9. 계산·구현 계약

SharpInterface가 transition pressure,양쪽 state,conversion law,source identity,허용 mode/domain을 명시하도록 계약화한다. unknown conversion,multiple unsupported jumps,surface stress는 명확한 typed unsupported 결과를 반환한다.

### R10. 연구 정리와 인계

one-jump conditional tier의 긍정적 완료조건과 실패시 제한되는 범위를 잠근다. independent smooth core는 계속 진행하며 arbitrary phase kinetics 또는 multi-jump 노드를 자동 추가하지 않는다. smooth 부분성과를 전체 production-v1 출하 성공으로 대체하지 않는다.

## 코딩 연구 C1–C10

구현·시험의 실제 결과를 보존한다. 계획에 존재하는 test 이름과 실제 실행한 test를 구별한다.

### C1. 목표와 기준 결과

기존 transfer_interface,native sharp root,source-exact C12 및 C17 decision 기록의 identity를 확인한다. 원본 rejected candidate와 admitted branch를 분리한 상태로 시작한다.

### C2. 코드·수식·데이터 조사

background phase event→source state query→jump transfer→DVODE restart→match determinant까지 경로를 따라간다. high-side geometry와 EOS-side 선택이 의도한 동일 interface를 가리키는지 확인한다.

### C3. 알고리즘·수치 설계

one-sided interpolation·physical jump·ordinary derivative knot를 별도 이벤트 타입으로 설계한다. B/A 또는 A/B conditioning을 측정해 overflow를 피하고 결과를 finite status만으로 승인하지 않는다.

### C4. 구현 소유권과 병렬화

N04까지의 유효 equation contract를 재사용하고 smooth limit/analytic transfer tests와 native source tests를 분리한다. DVODE workload는 최대 두 OS process로 제한하며 동일 process의 concurrent native calls는 금지한다.

### C5. 실제 구현

누락된 side tagging,error propagation,transfer scaling 또는 reproducible metadata만 구현한다. 물리적 q값이나 Maxwell pressure를 interpolation 편의를 위해 수정하지 않는다.

### C6. 소프트웨어 검증과 디버깅

입출력 phase reversal,zero jump,invalid conversion,nonfinite state,multiple unsupported jumps 및 source-domain mismatch를 테스트한다. inverse와 invariant의 expected value는 별도 직접 대수에서 계산한다.

### C7. 물리·과학 검증

slow/rapid traction과 각각 w/v continuity를 검사하고 Delta P를 독립 displacement expression에서 재계산한다. finite-support background와 실제 P=0 stellar surface의 차이를 같은 결과 파일에 기록한다.

### C8. 정확도·비용 검증

기존 source M2/M3의 interface/geometry sampling,TOV control,mode control 변화를 한 축씩 측정한다. physical jump를 smoothing한 결과는 convergence sequence에 넣지 않으며 unresolved branches를 분모에서 빼지 않는다.

### C9. 독립 코드 검토

한 독립 검토에서 conversion timescale 가정,orientation,small-omega conditioning 및 branch status 보존을 확인한다. actual defect만 수리하고 EOS390 전체 재심사나 재생성으로 범위를 확대하지 않는다.

### C10. 판정과 실행 인계

허용된 one-jump tier matrix,실제 native 실행 여부,transfer errors,실패와 다음 최소 조치를 저장한다. 원전-supported law와 numerically checked finite models를 구별하여 통합 검증 노드에 인계한다.

## 종료·실패·재개

interface physical law 불명확·source side 누락은 해당 sharp tier BLOCKED_INPUT/UNRESOLVED로 남긴다. 일반 smooth core를 막는 새 전역 gate로 만들지 않는다. small-omega transfer 문제는 수치 conditioning 실패이며 conversion law의 반증으로 해석하지 않는다. 기존 one-jump 범위를 넘는 추가 물리는 별도 후속 요청까지 deferred로 둔다. sharp 필수 claim이 충족되지 않으면 전체 N13 release는 BLOCKED다.

한 개 node_record에 R/C 근거, 실제 명령·source/input/build identity, 모든 AC 상태, 누적 예산, 남은 최소 행동을 기록한다. 다른 노드가 필요한 새 요구는 기존 DAG 밖에 보존하고 현재 노드를 증식시키지 않는다.


---

# N06 — 유한 주파수 창의 근 탐색과 조건수

C20의 native scan/Brent 경로를 보존하면서 근, 잔차, 후보 수용의 민감도를 구별하고 유한 탐색 창 안의 검출 근거를 반환한다.

**선행:** N04, N05 · **요구사항:** REQ-N06
**현재 상태:** NOT_STARTED · 미래 수용조건은 모두 NOT_RUN.
**자동 계산 상한:** CPU 7200 s, wall 3600 s, workers 4, 후보 3개.
**노드 내부 상한:** repair episode 1개/생산적 수정 최대 3회, 동일 blind retry 최대 1회, 기본 검토 R6/C9와 material risk 추가 검토 최대 1회.

## 입력과 산출물

경로는 대상 solver 저장소 root 기준이다. source는 고정 C20의 출발 파일, upstream은 선행 노드가 생성할 산출물이다. 선행 구현이 바꾼 source는 해당 upstream receipt의 새 commit/tree를 함께 소비한다.

| 종류 | 소유자 | 경로 |
|---|---|---|
| source | C20 | `python_frontend/compose_eos/stellar_cowling_native.py` |
| source | C20 | `python_frontend/compose_eos/stellar_sharp_native.py` |
| source | C20 | `fortran_eos/src/compose_eos_cowling_sharp_source_root.f90` |
| source | C20 | `fortran_eos/src/compose_eos_cowling_source_scan.f90` |
| source | C20 | `docs/COWLING_C20_NATIVE_TOV_PCHIP_20261123.md` |
| upstream | N04 | `docs/production/N04_COWLING_OPERATOR_SPEC.md` |
| upstream | N05 | `docs/production/N05_MAXWELL_INTERFACE_SPEC.md` |
| upstream | N05 | `artifacts/production/N05/transfer_checks.json` |

**생성할 산출물 — 현재 PLANNED_NOT_CREATED**

- `specs/production/root_contract.md`
- `python_frontend/tests/production/test_root_conditioning.py`
- `artifacts/production/N06/root_coverage.json`

**수정 소유 범위**

- `fortran_eos/src/compose_eos_cowling_source_scan.f90`
- `fortran_eos/src/compose_eos_cowling_sharp_source_root.f90`
- `python_frontend/compose_eos/stellar_cowling_native.py`

## 수용조건

다음 명령·파일은 미래 구현 뒤 실행할 계약이다. 현재 준비 단계에서 실행한 것으로 읽지 않는다.

### AC-N06-01 — NOT_RUN

각 탐색은 명시된 유한 창, 최대 2048 scan points/star, 중복 제거 규칙, 비유한·실패 구간 및 미해결 구간을 기록한다. sign-change scan만으로 spectrum completeness를 주장하지 않는다.

**검증:** 계획된 root coverage tests: 알려진 단순근·가까운 두 근·부호 변화 없는 접근근·pole·NaN 구간을 주입하고 반환 분류를 확인한다.

### AC-N06-02 — NOT_RUN

단순근에서는 정규화 잔차 변화와 dF/df를 이용한 주파수 민감도, bracket 폭, 독립 full-state join을 함께 보고한다. 임계값을 가로지르는 진단은 NUMERICALLY_UNRESOLVED다.

**검증:** 같은 물리 문제의 배경/ODE/roundoff perturbation을 넣어 delta f와 -delta F/F'를 비교하고 평탄근에서는 선형 추정을 invalid로 처리한다.

### AC-N06-03 — NOT_RUN

C20의 수학동등 PCHIP에서 변했던 44/287 raw admissions를 원인별로 설명한다. legacy compatibility record와 새 scientific assessment를 함께 보존하고 수용 임계값을 결과에 맞춰 넓히지 않는다.

**검증:** 고정 M2 factor .55, M3 .495/.75와 보존된 C19/C20 evidence를 대조한다. 각 차이는 실제 주파수·잔차·conditioning 근거에 연결한다.

### AC-N06-04 — NOT_RUN

채택된 root는 amplitude rescaling, matching-radius 변경, 독립 경계 residual에 대해 선언된 오차 안에서 유지된다.

**검증:** 계획된 scaling/match-point metamorphic tests 및 N08 독립 reference 결과를 N09에서 최종 교차검증한다.

## 이론 연구 R1–R10

순서대로 수행하고, 재사용 가능한 식·계산은 source identity와 전제를 확인한 뒤 인용한다. R10에서 C1의 입력을 고정한다.

### R1. 목표와 연구 계약

검출할 대상은 ell=2 f/p1 후보이며 창 밖의 모든 모드나 전체 spectrum을 증명하는 과제가 아님을 고정한다. 원 source campaign의 창·scan controls와 analytic fixture의 sigma_bar 창을 따로 입력으로 잠근다.

### R2. 원전·기존 근거 재사용

C13–C20의 scan/Brent/full-state join 기록과 최초 PCHIP 44/287 admission 변화의 실제 값을 읽는다. N04의 연속 ODE와 N05의 interface domain을 재사용하고 새로운 root finder 문헌은 조건수 문제를 해결할 한 후보에 한정한다.

### R3. 전제와 주장 정합성

F(f)=0, solver converged, physical boundary satisfied, branch identified, coverage certified를 별개 명제로 정렬한다. 정규화 F의 amplitude dependence와 내부 basis 변화에 따른 영향을 표로 만든다.

### R4. 유한 후보 탐색

기존 bracketed Brent, safeguarded sensitivity-assisted refinement, 실제 pole/미검출 위험이 있을 때만 phase/Riccati 한 후보를 비교한다. 최대 세 후보에서 비용·극점·phase jump·독립성의 판별식을 만든다.

### R5. 구성적 유도와 증명

단순근의 delta f=-delta F/(dF/df)+O(delta F^2)를 가정과 함께 유도한다. double/flat root에서는 이 식이 무효임을 보이고, determinant column scaling과 match-location의 연속 zero-set 불변성을 유도한다.

### R6. 독립 검증과 심사

부호 변화가 없는 근, determinant pole, non-finite shot, 거의 선형종속인 열, sharp transition 인접근을 반례로 점검한다. 문헌의 self-adjointness/Pruefer 조건이 이 finite-cutoff one-jump 문제에 성립하는지 확인하기 전 root-count 정리를 쓰지 않는다.

### R7. 판별 계산

세 개의 C20 sensitive source case와 synthetic known-root 사례에서 residual perturbation을 작은 범위로 실행한다. dF/df의 difference step 3개와 실제 root shift를 비교해 conditioning estimator의 사용 영역을 정한다.

### R8. 과학적 결과 판정

root existence, finite-window coverage, numerical conditioning을 각각 admitted/unresolved/rejected로 판정한다. 과거 raw admission flip은 구현오류·수치민감도·diagnostic conditioning 중 실제 근거에 해당하는 원인으로 분류한다.

### R9. 계산·구현 계약

native scan API가 반환할 bracket, root estimate, frequency unit, residual scale, estimated uncertainty, failure interval, evaluation count를 고정한다. root record가 mode label을 임의 생성하지 않도록 N07 계약에 넘긴다.

### R10. 연구 정리와 인계

선택한 알고리즘 한 개와 reference 한 개, finite scan budget, 미해결 구간, 변경되지 않은 legacy comparator를 저장한다. 이론 결과를 C1의 입력으로 넘기고 새 root 연구 노드를 생성하지 않는다.

## 코딩 연구 C1–C10

구현·시험의 실제 결과를 보존한다. 계획에 존재하는 test 이름과 실제 실행한 test를 구별한다.

### C1. 목표와 기준 결과

native source scan과 기존 root_xtol_hz=1e-5, join gate=1e-5를 compatibility baseline으로 기록한다. 새로운 uncertainty target은 이를 재해석하거나 바꾸지 않는 별도 production contract로 수용한다.

### C2. 코드·수식·데이터 조사

source_scan, sharp_source_root, native Python marshaling과 결과 serializer까지 호출 경로를 따라간다. 동일 f가 Hz인지 omega/c인지 ABI 경계마다 대조하고 실패 return code가 zero frequency로 저장되는지 검사한다.

### C3. 알고리즘·수치 설계

phase-local integration과 bracketed polishing을 유지하며 residual derivative와 uncertainty interval을 계산한다. 탐색은 최대 2048 shots/star, 최대 3 candidate algorithms, 유한 refinement depth를 갖게 한다.

### C4. 구현 소유권과 병렬화

synthetic root tests와 source sensitive-case replay를 독립 프로세스로 배치한다. 변경 대상은 scan/root/diagnostic으로 한정하고 공용 EOS나 interface 수식을 다시 작성하지 않는다.

### C5. 실제 구현

native 진단 필드와 실패구간 반환을 구현한다. refinement가 자원 한도에 도달하면 NUMERICALLY_UNRESOLVED를 반환하며 Python reference로 조용히 fallback하지 않는다.

### C6. 소프트웨어 검증과 디버깅

known-root, duplicate, empty bracket, pole, NaN, wrong-frequency-unit negative tests를 실제 실행한다. 기존 source-specific root regression과 ABI 오류 처리를 재사용하고 바뀐 부분만 추가 확인한다.

### C7. 물리·과학 검증

선택근의 중심/표면/interface full-state defect와 rescaling/match-point 불변성을 검증한다. 선형 시스템의 작은 determinant가 실제 접합된 eigenfunction을 보장하는지 독립적으로 확인한다.

### C8. 정확도·비용 검증

frequency grid, root tolerance, residual perturbation, arithmetic 순서에 대한 민감도를 측정한다. accepted root와 unresolved interval을 모두 비용 분모에 포함하고 미검출을 성능 향상으로 세지 않는다.

### C9. 독립 코드 검토

한 번의 독립 검토에서 sign-change completeness 주장, false-zero 처리, threshold crossing의 판정만 집중 점검한다. 실질적 결함을 같은 노드의 제한된 repair episode로 닫는다.

### C10. 판정과 실행 인계

root_coverage와 조건수 결과, 재실행 명령, 실제 source hashes를 저장한다. AC 충족 시 N07로 진행하고 실패하면 해당 의무와 가장 작은 재개 조치를 유지한다.

## 종료·실패·재개

고정 창/scan 예산으로 근을 구별하지 못하면 NUMERICALLY_UNRESOLVED로 종료한다. threshold 완화나 새 연구 노드 추가로 우회하지 않는다. 독립인 N08/N10 작업은 계속 가능하다.

한 개 node_record에 R/C 근거, 실제 명령·source/input/build identity, 모든 AC 상태, 누적 예산, 남은 최소 행동을 기록한다. 다른 노드가 필요한 새 요구는 기존 DAG 밖에 보존하고 현재 노드를 증식시키지 않는다.


---

# N07 — eigenfunction에 근거한 모드 식별과 추적

근의 정렬과 f/p1 이름을 분리하고 phase-local nodes, 물리 norm, overlap 및 continuation 근거를 통해 source 범위의 모드 identity를 확정한다.

**선행:** N06 · **요구사항:** REQ-N07
**현재 상태:** NOT_STARTED · 미래 수용조건은 모두 NOT_RUN.
**자동 계산 상한:** CPU 3600 s, wall 1800 s, workers 4, 후보 3개.
**노드 내부 상한:** repair episode 1개/생산적 수정 최대 3회, 동일 blind retry 최대 1회, 기본 검토 R6/C9와 material risk 추가 검토 최대 1회.

## 입력과 산출물

경로는 대상 solver 저장소 root 기준이다. source는 고정 C20의 출발 파일, upstream은 선행 노드가 생성할 산출물이다. 선행 구현이 바꾼 source는 해당 upstream receipt의 새 commit/tree를 함께 소비한다.

| 종류 | 소유자 | 경로 |
|---|---|---|
| source | C20 | `python_frontend/compose_eos/stellar_mode_continuation.py` |
| source | C20 | `python_frontend/compose_eos/stellar_sharp_native.py` |
| source | C20 | `fortran_eos/src/compose_eos_cowling_mode_nodes.f90` |
| source | C20 | `fortran_eos/src/compose_eos_cowling_mode_overlap.f90` |
| source | C20 | `fortran_eos/src/compose_eos_cowling_extended_branch.f90` |
| source | C20 | `docs/COWLING_KINETIC_PRODUCT_MAXWELL_20261123.md` |
| upstream | N06 | `specs/production/root_contract.md` |
| upstream | N06 | `artifacts/production/N06/root_coverage.json` |
| upstream | N04 | `docs/production/N04_COWLING_OPERATOR_SPEC.md` |

**생성할 산출물 — 현재 PLANNED_NOT_CREATED**

- `specs/production/mode_identity.md`
- `python_frontend/tests/production/test_mode_identity.py`
- `artifacts/production/N07/mode_identity.json`

**수정 소유 범위**

- `fortran_eos/src/compose_eos_cowling_mode_nodes.f90`
- `fortran_eos/src/compose_eos_cowling_mode_overlap.f90`
- `fortran_eos/src/compose_eos_cowling_extended_branch.f90`

## 수용조건

다음 명령·파일은 미래 구현 뒤 실행할 계약이다. 현재 준비 단계에서 실행한 것으로 읽지 않는다.

### AC-N07-01 — NOT_RUN

전체 profile의 phase/side, amplitude convention, W와 V의 서로 다른 단위를 보존한다. 공통 부호·amplitude 변화가 mode identity를 바꾸지 않는다.

**검증:** phase-local profile 및 normalization metamorphic tests, zero/missing phase/non-finite profile negative tests.

### AC-N07-02 — NOT_RUN

legacy W/V node 규칙, 0.95 overlap, 12% frequency step을 보존한 historical replay와 새로운 물리 norm diagnostic을 구별한다. 새 norm이 검증 전 기존 acceptance를 대체하지 않는다.

**검증:** 기존 test_cowling_mode_continuation_20261119.py와 source C17/C19 branch decisions를 비교하고 receipt에 두 판정을 별도 필드로 저장한다.

### AC-N07-03 — NOT_RUN

같은 배경의 positive kinetic product를 구현할 경우 positivity, analytic integral, phase sum을 통과한다. 서로 다른 별의 overlap은 선택한 transport에 의존하는 diagnostic으로 표시한다.

**검증:** N04/N05에서 유도된 kinetic norm과 phase trace 조건을 바탕으로 단일/두 phase fixture와 analytic constant-H integral을 비교한다. 별도 Green identity/자기수반성 정리는 요구하거나 가정하지 않는다.

### AC-N07-04 — NOT_RUN

near crossing, node count 변화, interface localization, ambiguous overlap은 유일한 f/p1 이름을 강제하지 않는다. 모든 source case에 label status와 이유를 반환한다.

**검증:** synthetic swapped-frequency profiles와 M3 factor 1.05 등의 source unresolved case를 확인한다. N08 smooth oracle와의 독립 mode-order 비교는 두 노드의 공통 후속인 N09에서 수행한다.

## 이론 연구 R1–R10

순서대로 수행하고, 재사용 가능한 식·계산은 source identity와 전제를 확인한 뒤 인용한다. R10에서 C1의 입력을 고정한다.

### R1. 목표와 연구 계약

식별 대상은 ell=2 f/p1 branch이며 모든 interface/g-mode 명명이나 radial stability 인증은 범위 밖으로 고정한다. 주파수 근, 국소 node signature, parameter continuation identity를 각각 정의한다.

### R2. 원전·기존 근거 재사용

C17/C19의 phasewise nodes/overlap 기록, 이미 존재하는 continuation tests, kinetic-product note와 Counsell 등의 Eq.(72)를 읽는다. 원문의 radial 변수와 저장소 W,V 정규화를 실제 변환해 재사용한다.

### R3. 전제와 주장 정합성

W_phys[L^3], V_phys[L^2], 저장 profile W/peak|W|, V/peak|W|[L^-1]를 구별한다. W,V가 각각 dimensionless라고 가정한 내적은 사용하지 않으며 node theorem의 가정과 source-specific heuristic을 분리한다.

### R4. 유한 후보 탐색

기존 phase-shape overlap, 같은 배경 kinetic norm, phasewise coordinate-transport overlap의 세 diagnostic을 비교한다. 자동 gate를 늘리는 대신 어떤 실제 ambiguity를 구별하는지 작은 예제로 평가한다.

### R5. 구성적 유도와 증명

K_ab=sum_phases integral (epsilon+P)/c^2 exp(Lambda-Phi)[W_a*W_b/r^2+ell(ell+1)V_a*V_b]dr를 이 convention에서 유도한다. regular variables에서는 r^(2ell)(w_a*w_b+ell(ell+1)v_a*v_b)로 변환하고 양성 조건·차원을 확인한다.

### R6. 독립 검증과 심사

cross-background overlap를 서로 다른 연산자의 orthogonality 정리로 해석하는 오류를 검사한다. sharp interface 양측 trace, tiny-core phase의 가중치 소실, near degeneracy에서 단일 vector보다 subspace가 필요한 조건을 검토한다.

### R7. 판별 계산

flat constant-H analytic integral, 부호반전, phase-local swapped shapes, 실제 M2/M3 ambiguous profiles를 계산한다. weighted와 기존 overlap이 다른 결정을 내리는 경우 원인을 eigenfunction/transport/해상도로 분해한다.

### R8. 과학적 결과 판정

각 candidate를 identified, candidate_only, identity_unresolved로 판정한다. lower-frequency candidate라는 이유만으로 f라 부르지 않고 아직 조성 정보를 받지 않은 barotrope에서 composition g-mode를 주장하지 않는다.

### R9. 계산·구현 계약

mode record에 candidate_id, node counts per phase, physical norm convention, overlap transport, tracked predecessor, uncertainty, identity status를 명세한다. N06 root evidence와 N09 accuracy evidence의 참조만 연결한다. N09 accuracy field는 미래 attachment 자리만 예약하고 N07 완료조건에 N09 결과를 요구하지 않는다.

### R10. 연구 정리와 인계

채택한 identity 규칙과 source-dependent 유효범위를 고정한다. 불필요한 norm gate 추가를 막고, 보존된 historical decision과 새로운 scientific diagnostic을 C1에 함께 전달한다.

## 코딩 연구 C1–C10

구현·시험의 실제 결과를 보존한다. 계획에 존재하는 test 이름과 실제 실행한 test를 구별한다.

### C1. 목표와 기준 결과

기존 C17/C19 80 decision records와 Python/native continuation 구현을 baseline으로 고정한다. source archive hash와 phase order를 읽고 old rejected/unresolved 상태를 미리 성공으로 바꾸지 않는다.

### C2. 코드·수식·데이터 조사

native profile export에서 Python serializer까지 W,V normalization과 phase_index/side가 유지되는지 추적한다. native node count, overlap, branch selector의 실제 consumer와 unused norm note를 구분한다.

### C3. 알고리즘·수치 설계

phase-local quadrature와 dimensionally homogeneous vector를 선택한다. 같은 배경 norm과 cross-background mapping은 별도 함수/fields로 두고 최대 한 개 새 diagnostic만 production 후보로 구현한다.

### C4. 구현 소유권과 병렬화

작은 analytic/synthetic profile tests와 source profile checks를 분리해 실행한다. 기존 profile를 재사용하고 norm 도입만으로 40-star ODE campaign을 반복하지 않는다.

### C5. 실제 구현

native norm/diagnostic 및 명시적 identity status를 구현한다. Python은 배열 전달·직렬화만 수행하고 missing phase를 0으로 채워 성공시키지 않는다.

### C6. 소프트웨어 검증과 디버깅

sign/amplitude invariance, phase sum, analytic integral, non-finite/missing/degenerate profiles를 테스트한다. 기존 frequency-nearest 실패 사례와 conditional V-node-change tests를 회귀로 사용한다.

### C7. 물리·과학 검증

고정 analytic/synthetic profile의 node/order 및 source-specific node/overlap classification을 대조한다. sharp candidate의 radial localization과 traction evidence를 보존한다. N08 oracle를 실제 소비하는 독립 mode-order 대조는 N09로 넘기며 N07에 숨은 N08 의존성을 만들지 않는다.

### C8. 정확도·비용 검증

profile points와 phase quadrature를 3수준에서 바꾸고 overlap의 threshold-straddling 여부를 측정한다. tiny-core contribution과 global overlap를 함께 보고하며 불안정한 identity는 unresolved로 남긴다.

### C9. 독립 코드 검토

독립 검토자는 원 profile와 normalization식, 실제 새 diagnostic의 한 consumer를 보고 검토한다. 진단만 추가하고 아무 결정·오차 설명에도 사용하지 않는 기능은 제거하거나 research-only로 명시한다.

### C10. 판정과 실행 인계

mode_identity.json에 완전한 source case 행렬·실패 이유·과거 판정과의 차이를 저장한다. identity가 확보된 subset과 미해결 subset을 명시하여 N09/N11로 넘긴다.

## 종료·실패·재개

유일한 identity가 없으면 frequency candidate를 보존하되 모드 label은 unresolved다. 기존 rejected 사례를 삭제하거나 density grid를 무한 세분하지 않으며 edge당 midpoint는 최대1개다.

한 개 node_record에 R/C 근거, 실제 명령·source/input/build identity, 모든 AC 상태, 누적 예산, 남은 최소 행동을 기록한다. 다른 노드가 필요한 새 요구는 기존 DAG 밖에 보존하고 현재 노드를 증식시키지 않는다.


---

# N08 — 독립 기준문제·reference solver·검증 oracle 묶음

생산 경로의 output을 golden truth로 복사하지 않는 독립 TOV/Cowling oracle를 마련한다. analytic limits,출판된 동일 Cowling 표,별도 coordinate/discretization reference를 구별하여 통합 정확도 검증에 제공한다.

**선행:** N01 · **요구사항:** REQ-N08
**현재 상태:** NOT_STARTED · 미래 수용조건은 모두 NOT_RUN.
**자동 계산 상한:** CPU 7200 s, wall 14400 s, workers 2, 후보 3개.
**노드 내부 상한:** repair episode 1개/생산적 수정 최대 3회, 동일 blind retry 최대 1회, 기본 검토 R6/C9와 material risk 추가 검토 최대 1회.

## 입력과 산출물

경로는 대상 solver 저장소 root 기준이다. source는 고정 C20의 출발 파일, upstream은 선행 노드가 생성할 산출물이다. 선행 구현이 바꾼 source는 해당 upstream receipt의 새 commit/tree를 함께 소비한다.

| 종류 | 소유자 | 경로 |
|---|---|---|
| source | C20 | `docs/REFERENCES.bib` |
| source | C20 | `python_frontend/compose_eos/stellar_background.py` |
| source | C20 | `python_frontend/compose_eos/stellar_cowling.py` |
| source | C20 | `python_frontend/compose_eos/stellar_sharp.py` |
| source | C20 | `docs/COWLING_C14_SEPARATED_NUMERICAL_ERROR_BUDGET_20261121.md` |
| source | C20 | `docs/COWLING_C20_NATIVE_TOV_PCHIP_20261123.md` |
| upstream | N01 | `docs/production/N01_PHYSICS_CONTRACT.md` |
| upstream | N01 | `specs/production/benchmark_matrix.json` |
| upstream | N00 | `artifacts/production/source_manifest.json` |
| source | C20 | `data/eos_missing_data_recalc_20261119/artifacts/EOS_ALL_REQUESTED_SOURCE_LOCKED_NESTED_20261119.zip` |

**생성할 산출물 — 현재 PLANNED_NOT_CREATED**

- `docs/production/N08_REFERENCE_SPEC.md`
- `validation/reference/analytic_fixtures.json`
- `validation/reference/yoshida_kojima_1997.json`
- `validation/reference/independent_cowling.py`
- `python_frontend/tests/production/test_independent_reference.py`
- `artifacts/production/N08/reference_receipt.json`

**수정 소유 범위**

- `validation/reference/`

## 수용조건

다음 명령·파일은 미래 구현 뒤 실행할 계약이다. 현재 준비 단계에서 실행한 것으로 읽지 않는다.

### AC-N08-01 — NOT_RUN

exact constant-energy TOV,Newtonian n=1 background 및 incompressible Cowling omega²=ell GM/R³ oracle의 가정·단위·EOS와 식을 고정한다. 불압축 oracle는 test-only이며 full-gravity Kelvin frequency를 Cowling 기준으로 쓰지 않는다.

**검증:** python -m pytest -q python_frontend/tests/production/test_independent_reference.py -k analytic

### AC-N08-02 — NOT_RUN

Yoshida–Kojima 1997 energy-density polytrope n=1,ell=2,C=0.1/0.2 표를 재현 입력으로 고정한다. sigma_bar=(1.52,3.43)/(1.35,2.99)의 두 decimal rounding을 반영한 absolute 0.01 문헌 sanity 기준은 신규 제안이며 precision oracle로 오용하지 않는다.

**검증:** validation/reference/yoshida_kojima_1997.json의 원전·EOS·compactness·rounding 계약 및 reference 실행

### AC-N08-03 — NOT_RUN

생산 RHS/EOS interpolation을 import하지 않는 별도 reference를 준비하고 analytic EOS f/p1를 두 해상도·정밀도에서 확인한다. 다른 root finder만 같은 shooting residual에 적용한 결과는 독립 operator 검증으로 인정하지 않는다.

**검증:** python -m pytest -q python_frontend/tests/production/test_independent_reference.py -k reference; import/dependency audit

### AC-N08-04 — NOT_RUN

reference의 finite numerical sensitivity와 모델/문헌오차를 분리한다. reference frequency 계산불확도 목표는 N09와 동일한 max(0.1 Hz,1e-4|f|), production/reference 비교 목표는 max(0.3 Hz,3e-4|f|)로 단일화한다. 이는 신규 제안값이며 현재 달성 성능이나 과거 0.005 Hz migration comparator가 아니다. 두 계산의 불확실도와 reference 안정성을 함께 제시한다.

**검증:** artifacts/production/N08/reference_receipt.json의 refinement·실행·error budget 검토

## 이론 연구 R1–R10

순서대로 수행하고, 재사용 가능한 식·계산은 source identity와 전제를 확인한 뒤 인용한다. R10에서 C1의 입력을 고정한다.

### R1. 목표와 연구 계약

N01의 scientific contract를 받아 oracle가 검증할 finite ell=2 f,p1와 background 범위를 고정한다. N08은 생산 구현 완성을 기다리지 않는 독립 branch이며 실제 production/reference 통합 비교는 downstream 검증 노드가 맡는다.

### R2. 원전·기존 근거 재사용

Yoshida–Kojima MNRAS289,117(1997)의 EOS definition와 Tables1–4,constant-density TOV 원전,표준 Cowling boundary 원전을 읽는다. SciSpace의 2022 duplicate 연도와 publisher 1997을 구별하여 정확한 citation을 잠근다.

### R3. 전제와 주장 정합성

published P=k epsilon^(1+1/n)와 rest-mass polytrope P=K rho0^Gamma,epsilon=rho0c²+P/(Gamma−1)를 별개의 fixture로 정의한다. sigma_bar=omega/sqrt(GM/R³)와 C=GM/(Rc²)로 scale-independent 비교량을 고정한다.

### R4. 유한 후보 탐색

세 oracle class를 정한다: closed-form background/limit,출판표,독립 numerical BVP. Numerical route는 r-coordinate second-order/collocation을 우선하고 구현 불안정이 확인될 때만 고정밀 독립 shooting으로 교체하여 최대 세 방법 안에서 끝낸다.

### R5. 구성적 유도와 증명

V'=2Phi'V−e^Lambda W/r²에서 W를 제거해 reference second-order equation을 유도하고 regular/surface conditions를 옮긴다. incompressible potential flow와 Delta P=0로 Cowling omega²=ell GM/R³를 직접 얻는다.

### R6. 독립 검증과 심사

full-GR versus Cowling,zero-pressure analytic surface versus source finite cutoff,energy-density versus rest-mass polytrope를 교차 점검한다. Published table의 rounding interval과 original ODE 모델 차이를 numerical roundoff와 혼동하지 않는다.

### R7. 판별 계산

C=0.1,0.2의 n=1 ell=2 f/p1 및 낮은 compactness analytic limit을 유한 검증 행렬로 정한다. 독립 reference의 discretization/precision 변화와 root identity를 실제로 판별하는 최소 실행을 설계한다.

### R8. 과학적 결과 판정

analytic exactness,literature consistency,finite reference convergence를 별도 근거상태로 판정한다. 표와의 일치만으로 1e-4 정확도를 선언하지 않고 reference residual만으로 true spectrum completeness를 주장하지 않는다.

### R9. 계산·구현 계약

fixture 입력,source URL/식 번호,unit convention,expected interval,reference software identity와 실행 명령을 machine-readable oracle contract로 작성한다. 생산 output에서 expected values를 생성하지 않는다.

### R10. 연구 정리와 인계

사용 가능한 reference subset와 미실행/blocked 사례를 인계한다. 문헌 데이터가 불충분한 항목은 precision oracle에서 제외하되 출판표 sanity 역할을 보존하고 새 문헌 탐색 노드를 증식시키지 않는다.

## 코딩 연구 C1–C10

구현·시험의 실제 결과를 보존한다. 계획에 존재하는 test 이름과 실제 실행한 test를 구별한다.

### C1. 목표와 기준 결과

별도 validation/reference 디렉터리를 준비하고 production package와 import 경계를 점검한다. Python/SciPy/mpmath 등 실제 버전과 compiler 유무를 기록하며 도구 부재를 수학적 실패로 처리하지 않는다.

### C2. 코드·수식·데이터 조사

analytic EOS→background→독립 perturbation operator→boundary solver→dimensionless output의 자체 경로를 만든다. 기존 Python solver는 비교 대상과 설계 참고이며 reference oracle의 RHS로 그대로 import하지 않는다.

### C3. 알고리즘·수치 설계

r-coordinate boundary grid와 center/surface regularization을 설계하고 collocation spurious modes를 residual·refinement·node count로 거른다. 한 방법이 실패하면 진단 근거가 있는 고정밀 alternative 한 가지로 전환한다.

### C4. 구현 소유권과 병렬화

analytic background와 원전 table 계약 작성은 병렬 진행하고 numerical reference는 둘이 확정된 뒤 실행한다. 최대 두 process와 선언한 CPU budget을 사용하며 대량 EOS390 campaign을 이 node에 포함하지 않는다.

### C5. 실제 구현

독립 reference와 fixture loader,원전 rounded intervals,실패 보존 출력을 구현한다. source-supported finite surface와 analytic zero-surface fixture를 다른 case id로 유지한다.

### C6. 소프트웨어 검증과 디버깅

fixture units,polytrope convention,scale invariance,invalid interval 및 expected-value origin을 검증한다. 독립 코드가 생산 import를 사용하거나 임의 output를 golden data로 쓰면 검증 실패로 남긴다.

### C7. 물리·과학 검증

constant-density TOV와 Newtonian Cowling limit을 실행해 부호·c factors·surface BC를 확인한다. Published n=1,C=0.1/0.2 Cowling f/p1와만 비교하고 full-GR 열은 model discrepancy 설명으로 보존한다.

### C8. 정확도·비용 검증

reference mesh/precision/start radius를 바꾼 finite sensitivity와 solver residual을 기록한다. nonmonotone 변화에는 임의 Richardson extrapolation을 적용하지 않고 허용된 matrix 내 안정 구간을 보고한다.

### C9. 독립 코드 검토

한 번의 독립 검토로 oracle independence,원전 EOS/table extraction,rounding tolerance 및 boundary convention을 확인한다. 검토자가 발견한 실제 오류만 수정하고 추가 심사 트리를 만들지 않는다.

### C10. 판정과 실행 인계

reference code,input hashes,actual command,환경,expected intervals,측정 결과와 unresolved 항목을 저장한다. N08 완료는 oracle 준비·검증 완료이며 생산 solver가 전체 정확도 gate를 통과했다는 뜻이 아님을 통합 노드에 명시한다.

## 종료·실패·재개

원전 표의 EOS/units를 재현할 수 없으면 해당 문헌 benchmark는 UNRESOLVED_INPUT이며 수치를 임의 조정하지 않는다. reference numerical instability는 방법 실패로 기록하고 선언한 대안 한 가지까지만 시도한다. precision target 미달은 그대로 보존하며 document sanity check로 정확도 달성을 대체하지 않는다. 새 source/모드 범위는 DAG 노드로 자동 추가하지 않는다.

한 개 node_record에 R/C 근거, 실제 명령·source/input/build identity, 모든 AC 상태, 누적 예산, 남은 최소 행동을 기록한다. 다른 노드가 필요한 새 요구는 기존 DAG 밖에 보존하고 현재 노드를 증식시키지 않는다.


---

# N09 — 관측량 오차 예산과 수치 수렴 인증

M,R,f,p1의 계산오차를 EOS source/표현 오차 및 Cowling 모델오차와 분리하고 고정 benchmark 행렬에 대해 달성 가능한 수치 정확도를 증거로 판정한다.

**선행:** N03, N05, N07, N08 · **요구사항:** REQ-N09
**현재 상태:** NOT_STARTED · 미래 수용조건은 모두 NOT_RUN.
**자동 계산 상한:** CPU 14400 s, wall 7200 s, workers 4, 후보 3개.
**노드 내부 상한:** repair episode 1개/생산적 수정 최대 3회, 동일 blind retry 최대 1회, 기본 검토 R6/C9와 material risk 추가 검토 최대 1회.

## 입력과 산출물

경로는 대상 solver 저장소 root 기준이다. source는 고정 C20의 출발 파일, upstream은 선행 노드가 생성할 산출물이다. 선행 구현이 바꾼 source는 해당 upstream receipt의 새 commit/tree를 함께 소비한다.

| 종류 | 소유자 | 경로 |
|---|---|---|
| source | C20 | `python_frontend/tests/test_cowling_c14_native_error_budget.py` |
| source | C20 | `python_frontend/tests/test_c15_tov_source_convergence.py` |
| source | C20 | `scripts/audit_c20_tov_migration.py` |
| source | C20 | `fortran_eos/src/compose_eos_cowling_error_budget.f90` |
| upstream | N01 | `specs/production/benchmark_matrix.json` |
| upstream | N03 | `artifacts/production/N03/background_refinement.json` |
| upstream | N05 | `artifacts/production/N05/sharp_release_matrix.json` |
| upstream | N07 | `artifacts/production/N07/mode_identity.json` |
| upstream | N08 | `artifacts/production/N08/reference_receipt.json` |
| upstream | N08 | `validation/reference/independent_cowling.py` |

**생성할 산출물 — 현재 PLANNED_NOT_CREATED**

- `specs/production/error_budget.md`
- `python_frontend/tests/production/test_error_budget.py`
- `artifacts/production/N09/accuracy_matrix.json`
- `artifacts/production/N09/failed_controls.json`

**수정 소유 범위**

- `fortran_eos/src/compose_eos_cowling_error_budget.f90`

## 수용조건

다음 명령·파일은 미래 구현 뒤 실행할 계약이다. 현재 준비 단계에서 실행한 것으로 읽지 않는다.

### AC-N09-01 — NOT_RUN

사전 채택 목표는 smooth analytic fixture의 상대 M,R 계산불확도<=1e-6, identified f/p1 계산불확도<=max(0.1 Hz,1e-4|f|)다. 수치는 현재 성능이 아니라 계획의 요구값이며 미달은 미달로 기록한다.

**검증:** 고정 세 수준 수렴과 독립 N08 oracle 비교를 실행하고 상호 일치만으로 엄밀 상한이라고 쓰지 않는다.

### AC-N09-02 — NOT_RUN

center start, surface cutoff, EOS representation, TOV interpolation, mode integration, root polishing 및 roundoff 영향을 별도로 평가한다. 유효한 독립 perturbation 근거 없이 오차를 RSS로 합치지 않는다.

**검증:** 6 representative cases의 one-factor sensitivity와 최종 결합 controls; 최대96 targeted root jobs 안에서 지배 항을 식별한다.

### AC-N09-03 — NOT_RUN

현재 source model의 고정 finite surface에서 solver accuracy를 인증하고 surface-model dependence를 별도 제공한다. source support가 없는 P=0 외삽으로 vacuum-star accuracy를 주장하지 않는다.

**검증:** 고정 h_surface에서 내부 수렴, 유효 source support 안의 h_surface 변화, analytic vacuum fixture의 endpoint oracle를 분리한 표.

### AC-N09-04 — NOT_RUN

N06/N07의 uncertainty interval이 admission/identity threshold를 가로지르면 UNRESOLVED를 유지한다. N08 독립 계산과의 f 차이는 max(0.3 Hz,3e-4|f|)를 목표로 하되 reference uncertainty를 함께 보고한다.

**검증:** M2/M3 conditioned 및 near-onset 사례를 모두 포함; coarse literature table는 별도 rounding-aware sanity comparator로만 사용.

### AC-N09-05 — NOT_RUN

지원 case, unsupported, physics/source rejection, numerical unresolved, environment failure를 전부 보존한 accuracy matrix를 반환한다.

**검증:** 모든 고정 benchmark ID 존재·중복 없음·누락 시 fail, 실패 control을 성공으로 바꾼 negative fixture 거부.

## 이론 연구 R1–R10

순서대로 수행하고, 재사용 가능한 식·계산은 source identity와 전제를 확인한 뒤 인용한다. R10에서 C1의 입력을 고정한다.

### R1. 목표와 연구 계약

인증할 물리량은 고정 입력·closure·surface model에서의 M,R와 identified f/p1로 정한다. science question에 필요한 정확도와 numerical estimate/rigorous bound의 차이를 선언한다.

### R2. 원전·기존 근거 재사용

기존 C14/C15 convergence evidence, C20 migration comparators, N08 원전과 독립 reference를 재사용한다. 그 어느 자료도 전체 source EOS 오차나 full-GR 모델오차의 상한으로 확대하지 않는다.

### R3. 전제와 주장 정합성

source uncertainty, interpolation/model representation, center cutoff, surface model, TOV ODE, geometry interpolation, Cowling ODE, root/roundoff를 분리한다. reference solver가 공유하는 EOS와 물리식의 공통 오차를 명시한다.

### R4. 유한 후보 탐색

three-level refinement, defect/residual estimator, independent-method agreement 중 최대3개의 상보적 추정법을 비교한다. 전체 Cartesian sweep 대신 지배오차를 구별하는 6-case one-factor 설계를 만든다.

### R5. 구성적 유도와 증명

f=omega/(2pi)와 root sensitivity를 통해 각 perturbation의 관측량 영향을 전개한다. smooth asymptotic regime에서만 Richardson order를 추정하고 finite-interface/endpoint nonsmoothness에서는 관측된 차이와 envelope를 보고한다.

### R6. 독립 검증과 심사

false plateau, cancellation, 동일 EOS interpolant를 공유한 두 solver의 공통오차, 과도한 relative error near zero를 검토한다. 조밀한 표 자체를 진짜 EOS라고 가정해 uncertainty를 지우지 않는다.

### R7. 판별 계산

먼저 6 representative cases에 3수준 one-factor controls를 실행할 정확한 matrix를 고정한다. at most96 targeted root jobs, 고정 resolution/precision levels, measured CPU ceiling 안에서 지배항과 unresolved threshold를 구별한다.

### R8. 과학적 결과 판정

각 observable을 target_met, target_not_met, unresolved, not_applicable로 판정한다. 표면을 다르게 바꿔 목표에 들어온 결과는 동일 모델의 개선으로 채택하지 않고 별도 model sensitivity로 남긴다.

### R9. 계산·구현 계약

accuracy certificate에 값·단위·source/model identity·추정법·범위·오차 항·reference uncertainty·미해결 의무를 명세한다. 오차를 계산하지 않은 결과에 기본 0 또는 success를 쓰지 않는다.

### R10. 연구 정리와 인계

고정 tolerance contract와 실제 달성 상태, bounded failures, 다음 최소 조치를 보존한다. 수렴 연구를 새 DAG로 증식시키지 않고 C1의 구현 검증 및 N12 동일오차 비교에 필요한 정의를 넘긴다.

## 코딩 연구 C1–C10

구현·시험의 실제 결과를 보존한다. 계획에 존재하는 test 이름과 실제 실행한 test를 구별한다.

### C1. 목표와 기준 결과

N03/N05/N07에서 선정한 backend와 정확한 입력·controls·모드 identity를 고정한다. 목표 tolerance와 historical gate를 별도 JSON 필드로 넣고 기존 기준을 결과에 맞춰 수정하지 않는다.

### C2. 코드·수식·데이터 조사

기존 native sweep/error-budget API의 각 제어변수가 실제 어떤 오차 항을 바꾸는지 추적한다. surface_h 변경이 배경·주파수 time normalization·boundary condition을 함께 바꾸는 점을 표시한다.

### C3. 알고리즘·수치 설계

bounded matrix driver를 설계하여 각 control의 값, base case와의 공통 입력, runtime, stderr, numeric status를 한 행으로 보존한다. 한 실패가 나머지 독립 run의 배열/COMMON 상태에 전파되지 않게 한다.

### C4. 구현 소유권과 병렬화

independent process 최대4개, process당 BLAS/OMP1개, 최대96 targeted jobs와 finite wall/CPU 한도를 적용한다. 40-star acceptance campaign은 N13에만 한 번 맡겨 중복 실행하지 않는다.

### C5. 실제 구현

기존 native sweep를 재사용하여 변화별 M,R,f와 diagnostic uncertainty를 산출한다. reference solve는 명시적 reference_backend로만 호출하고 production result와 구별해 저장한다.

### C6. 소프트웨어 검증과 디버깅

invalid tolerance, NaN output, missing case, altered source hash, partial run 재개, false-success receipt를 검사한다. 실패 행도 matrix에 존재하며 report generator가 이를 제외하지 않는지 검증한다.

### C7. 물리·과학 검증

N08 analytic/published/reference 결과와 비교하고 단위·EOS convention·surface policy 불일치를 먼저 배제한다. node/traction/boundary condition이 다른 근 사이의 작은 주파수 차이를 수렴 근거로 채택하지 않는다. 여기서 N07 mode identity와 N08 independent mode order를 처음 결합하여 비교한다.

### C8. 정확도·비용 검증

one-factor와 최종 combined controls를 실제 실행하고 M,R,f,p1의 수렴 추세·plateau·conditioned interval을 계산한다. 목표 미달 case는 엄격한 원인 분류와 함께 남기고 더 강한 정밀도·해상도 탐색은 고정 예산 안에서 한 번만 수행한다.

### C9. 독립 코드 검토

독립 검토자는 원 matrix·실제 control값·reference provenance를 보고 target 판정과 uncertainty 해석을 확인한다. 새로운 material defect가 없으면 이미 검증한 EOS나 build chain을 다시 감사하지 않는다.

### C10. 판정과 실행 인계

accuracy_matrix와 실패 controls, 실행 환경·정확한 명령·총 비용을 저장한다. 이 노드의 PASS는 선언된 benchmark 범위의 수치 계약 충족이며 full-GR accuracy나 모든 EOS로 일반화하지 않는다.

## 종료·실패·재개

96 targeted jobs 또는 예산 종료 시 결과를 target_not_met/unresolved로 고정한다. 수용값 완화·추가 EOS·새 오차감사 노드를 자동 생성하지 않는다. 목표 변경은 현재 v1의 실패 사실을 보존하는 별도 사용자 결정이다.

한 개 node_record에 R/C 근거, 실제 명령·source/input/build identity, 모든 AC 상태, 누적 예산, 남은 최소 행동을 기록한다. 다른 노드가 필요한 새 요구는 기존 DAG 밖에 보존하고 현재 노드를 증식시키지 않는다.


---

# N10 — 설치·빌드·ABI·캐시·프로세스 안전성

소스 checkout 밖에서도 동일한 native solver를 설치·빌드·호출하고, 동시 시작이나 중단 후에도 불완전한 실행파일과 DVODE 공유 상태가 연구 결과에 섞이지 않는 실행 기반을 완성한다.

**선행:** N00 · **요구사항:** REQ-N10
**현재 상태:** NOT_STARTED · 미래 수용조건은 모두 NOT_RUN.
**자동 계산 상한:** CPU 3600 s, wall 7200 s, workers 2, 후보 2개.
**노드 내부 상한:** repair episode 1개/생산적 수정 최대 3회, 동일 blind retry 최대 1회, 기본 검토 R6/C9와 material risk 추가 검토 최대 1회.

## 입력과 산출물

경로는 대상 solver 저장소 root 기준이다. source는 고정 C20의 출발 파일, upstream은 선행 노드가 생성할 산출물이다. 선행 구현이 바꾼 source는 해당 upstream receipt의 새 commit/tree를 함께 소비한다.

| 종류 | 소유자 | 경로 |
|---|---|---|
| source | C20 | `pyproject.toml` |
| source | C20 | `fortran_eos/build.sh` |
| source | C20 | `fortran_eos/vendor/odepack/vode.f` |
| source | C20 | `fortran_eos/vendor/slsqp/PROVENANCE.json` |
| source | C20 | `python_frontend/compose_eos/native.py` |
| source | C20 | `python_frontend/compose_eos/stellar_cowling_native.py` |
| source | C20 | `python_frontend/compose_cowling/solver.py` |
| source | C20 | `scripts/bench_c20_native_tov_pchip.sh` |
| source | C20 | `scripts/bench_c17_extended_parallel.sh` |
| source | C20 | `oscillation_source/tools/atomic_io.py` |
| source | C20 | `docs/COWLING_C20_NATIVE_TOV_PCHIP_20261123.md` |
| upstream | N00 | `artifacts/production/source_manifest.json` |
| upstream | N00 | `artifacts/production/baseline_inventory.json` |

**생성할 산출물 — 현재 PLANNED_NOT_CREATED**

- `python_frontend/tests/production/test_install_artifact_closure.py`
- `python_frontend/tests/production/test_native_build_identity.py`
- `python_frontend/tests/production/test_native_concurrency.py`
- `docs/production/N10_BUILD_AND_RUNTIME_CONTRACT.md`
- `requirements/production-reference.lock`
- `artifacts/production/N10/build_manifest.json`
- `artifacts/production/N10/install_and_concurrency_results.json`

**수정 소유 범위**

- `pyproject.toml`
- `fortran_eos/build.sh`
- `python_frontend/compose_eos/native.py`
- `python_frontend/compose_eos/stellar_cowling_native.py`
- `python_frontend/compose_cowling/solver.py`

## 수용조건

다음 명령·파일은 미래 구현 뒤 실행할 계약이다. 현재 준비 단계에서 실행한 것으로 읽지 않는다.

### AC-N10-01 — NOT_RUN

wheel과 sdist가 선택된 solver 경로의 중첩 Fortran 소스, app, support, ODEPACK/LINPACK/SLSQP 의존 파일 및 배포에 필요한 license/provenance를 포함한다. 저장소 밖의 새 환경에서 source-tree fallback 없이 설치하고 native smooth 및 sharp 실행파일을 빌드·호출한다.

**검증:** 미래 구현 후 python -m build 및 python -m pytest -q python_frontend/tests/production/test_install_artifact_closure.py 실행; 별도 temporary working directory에서 설치한 wheel의 실제 파일 목록, 컴파일 명령, smoke 결과를 보존한다. build 성공과 native smoke 성공을 별도 기록한다.

### AC-N10-02 — NOT_RUN

캐시 identity가 소스 상대경로와 bytes, compiler 실제 경로·binary hash·version·target, flags, 링크 ABI 및 의존 라이브러리 identity를 포함한다. 한 항목만 바뀌어도 stale artifact를 재사용하지 않으며, 동일 identity는 검증된 artifact를 재사용한다.

**검증:** 미래 test_native_build_identity.py에서 source/flag/compiler/ABI 단일변경 및 unchanged control을 각각 실행한다. 기존 fortran_eos/build.sh의 --signature/--ensure, flock, unique staging과 before/after signature 검사를 재사용·확장했는지 diff로 확인한다.

### AC-N10-03 — NOT_RUN

cold cache의 두 동시 호출과 빌드 중단에서 partial executable·공유 .tmp 충돌·서로 다른 module/object 혼입이 없다. 기존 유효 artifact를 유지하거나 명시적으로 build failure를 반환하고, 실행 가능한 완결 artifact만 게시한다.

**검증:** 미래 test_native_concurrency.py에서 workers=2 cold-build 충돌, compile 실패, publish 직전 중단, source 변경 중 빌드의 네 경우를 검사한다. 새 병렬 빌드 프레임워크를 만들지 않고 기존 lock/staging의 적용 범위를 확장한다.

### AC-N10-04 — NOT_RUN

DVODE의 비재진입 COMMON 상태는 OS process별로 격리되고 동일 process의 동시 진입은 명시적으로 거부하거나 직렬화한다. 1-process와 2-process의 같은 물리 입력은 수치 허용오차 안에서 같은 결과·실패 분류를 반환한다.

**검증:** 미래 test_native_concurrency.py에서 독립 process 두 개의 반복 실행과 동일 process 동시 호출 negative control을 검사한다. thread 수와 BLAS/OpenMP 환경을 기록하며 thread-safe라는 주장은 하지 않는다.

### AC-N10-05 — NOT_RUN

지원 Python·NumPy·SciPy·compiler 조합은 실제 설치·빌드·smoke가 수행된 명시적 profile로 한정한다. C20 byte-compatibility profile의 SciPy 1.17.0 의존과 일반 numerical-equivalence profile을 구분하고 compiler 부재를 환경 오류로 반환한다.

**검증:** 미래 production-reference.lock과 build_manifest.json을 대조하고 각 profile의 package metadata/Python 호환성을 설치로 확인한다. compiler 없음 negative control은 구조화 오류를 내야 하며 현재 환경의 gfortran 부재를 native 계산 PASS로 대체하지 않는다.

## 이론 연구 R1–R10

순서대로 수행하고, 재사용 가능한 식·계산은 source identity와 전제를 확인한 뒤 인용한다. R10에서 C1의 입력을 고정한다.

### R1. 목표와 연구 계약

N00의 source authority에 대해 설치된 계산의 동일성이 무엇인지 정의한다. 소스·compiler·ABI의 재현 계약과 물리 결과의 numerical equivalence를 분리하고, smooth 및 sharp 경로 모두를 설치 수용 범위로 고정한 계약표를 반환한다.

### R2. 원전·기존 근거 재사용

fortran_eos/build.sh의 signature, flock, unique staging, source-change detection과 native.py, solver.py, stellar_cowling_native.py의 각 빌드·로딩 경로를 읽는다. 기존 구현에서 재사용할 보호장치와 보호되지 않은 경로를 함수·파일별로 연결한 지도를 반환한다.

### R3. 전제와 주장 정합성

pyproject의 data-files glob이 recursive Fortran source와 vendor 의존 폐포를 충족하는지 대조한다. SciPy>=1.7이라는 선언과 C20의 SciPy 1.17.0 평가순서 의존이 동일한 지원 주장인지 판별하여 packaging 누락, ABI 미포함 cache, reference-version 의존을 서로 다른 의무로 기록한다.

### R4. 유한 후보 탐색

후보는 기존 build.sh를 필요한 native target에 확장하는 방안과 기존 script의 동일 lock/staging 규칙을 경량 wrapper로 재사용하는 방안 두 개로 제한한다. 중복 캐시·새 scheduler·두 번째 build framework를 도입하지 않는 조건에서 설치 위치, 공유 라이브러리 및 executable의 공통 identity 표현을 선택한다.

### R5. 구성적 유도와 증명

artifact key의 입력 집합과 publish 전제인 source/build signature 동일성 및 모든 target의 성공을 논증한다. lock 획득→unique staging→완결 검사→atomic publish의 상태 전이에서 중단된 작업이 유효 artifact로 관찰되지 않는 조건과 여러 파일 publish의 manifest commit-point를 명시한다.

### R6. 독립 검증과 심사

compiler 교체, 같은 이름의 다른 ABI library, 두 cold callers, compile 중 소스 변경, publish 중 kill의 반례 시나리오를 구성한다. 기존 script가 이미 방어하는 사례는 재사용하고 실제 미보호 경로만 수정 대상으로 남긴다.

### R7. 판별 계산

작은 임시 artifact와 실패하는 가짜 compiler를 사용해 필요한 상태 전이·identity 판별을 경량 실행으로 확인한다. 이 검사는 빌드 제어 논증을 지지할 뿐 native scientific smoke를 대신하지 않으며, 실제 compiler가 없으면 후자는 blocked로 보존한다.

### R8. 과학적 결과 판정

사용할 build 경로와 지원 profile을 선택하고 각 반례가 fixed, open, environment-blocked 중 어디에 해당하는지 판정한다. cache hit가 byte/ABI identity를 의미하는 범위와 process 결과 비교가 numerical identity를 의미하는 범위를 따로 정리한다.

### R9. 계산·구현 계약

build request, artifact manifest, structured failure, cache-hit 판정의 필드를 구현 계약으로 확정한다. 기존 NativeExecutionError의 category/operation을 재사용하고 누락 compiler, compile failure, ABI mismatch, unsafe concurrency의 관찰 가능한 결과를 구체화한다.

### R10. 연구 정리와 인계

선택한 설계, 재사용한 lock/staging 근거, planned tests, 지원 profile 및 남은 compiler 실행 의무를 N10 계약 하나에 기록한다. 이론 설계 완료와 clean-install/native smoke 실행 완료를 구분해 코딩 단계에 전달한다.

## 코딩 연구 C1–C10

구현·시험의 실제 결과를 보존한다. 계획에 존재하는 test 이름과 실제 실행한 test를 구별한다.

### C1. 목표와 기준 결과

N00의 exact source SHA에서 pyproject와 세 native entrypoint를 baseline으로 고정한다. 현재 gfortran 부재와 설치·Python 검사 성공 범위를 별도로 기록하고, N10의 build/install/concurrency acceptance를 실행 목록으로 만든다.

### C2. 코드·수식·데이터 조사

solver.py::_compile_solver, stellar_cowling_native.py::_native_library, native.py::executable가 읽는 모든 소스·vendor·라이브러리를 추적한다. wheel 내부 기대 파일과 실제 data-files 항목의 차이를 산출하고 중첩 source 및 ODEPACK 누락을 재현할 focused failing test를 작성한다.

### C3. 알고리즘·수치 설계

기존 build.sh에 필요한 target·identity 확장을 설계하고 공유 .tmp 대신 기존 unique staging 규약을 적용한다. compiler/ABI 변경의 invalidate, read-only installed prefix의 사용자 cache 위치, 실패 시 기존 artifact 보존을 구체적인 테스트 assertion으로 정한다.

### C4. 구현 소유권과 병렬화

설치 closure, build identity, process isolation 세 작업을 같은 N10 내부에서 분담하되 build.sh 수정 소유자는 한 명으로 고정한다. 최대 2개 process와 명시된 예산으로 clean wheel, sdist, cache collision, scientific smoke 순서를 고정한다.

### C5. 실제 구현

pyproject data-files와 기존 native entrypoint를 수정하여 빠진 소스 폐포를 포함하고 동일한 build identity·lock·staging 경로로 실행하게 한다. executable 존재만으로 cache hit를 인정하는 경로를 manifest 검증으로 바꾸며 Python numerical fallback은 추가하지 않는다.

### C6. 소프트웨어 검증과 디버깅

미래 test_install_artifact_closure.py, test_native_build_identity.py, test_native_concurrency.py를 실행해 누락 파일, compiler 부재, 중단, 동시 시작의 예상 오류를 확인한다. 실제 compiler가 필요한 tests가 skip되면 그 수와 이유를 기록하고 N10 전체 PASS로 집계하지 않는다.

### C7. 물리·과학 검증

설치된 package에서 고정 smooth와 sharp 입력을 실행해 source checkout의 선택된 solver와 물리 출력·mode status·실패 이유가 일치하는지 확인한다. executable hash와 native path를 기록하여 우연한 기존 cache·환경변수 source fallback 사용을 배제한다. 이 smoke는 N00에서 고정한 baseline 결과에 대한 설치 동등성 검사이며 N09의 전체 수치오차 인증을 미리 요구하지 않는다.

### C8. 정확도·비용 검증

동일 identity의 warm cache와 cold build를 분리 측정하고 1/2-process 반복에서 N00이 동결한 baseline smoke 비교 기준을 적용한다. 다른 compiler/profile에서는 이 기준의 numerical equivalence를 확인하고 byte parity는 C20 reference profile에만 별도 적용한다; release 전체 정확도는 이후 N09가 판정한다.

### C9. 독립 코드 검토

한 명의 검토자가 wheel 파일 목록, cache-key 입력, publish 상태 전이와 DVODE 동시 진입 보호를 원자료로 점검한다. 실제 결함만 동일 N10 수정 episode에서 교정하고 해당 focused regression만 재실행한다.

### C10. 판정과 실행 인계

빌드·설치·동시성 결과를 build_manifest와 test receipt에 저장하고, 성공한 profile만 지원 목록에 올린다. native compiler 실행이 끝나지 않은 상태에서는 environment-blocked와 정확한 재개 명령을 남기며 N11에 검증된 build artifact만 전달한다.

## 종료·실패·재개

동일 build 명령의 원인불명 재시도는 최초와 진단 1회로 제한한다. compiler/권한 부재는 환경 blocker이며 과학 실패가 아니다. 진단된 코드 수정은 기존 N10 범위와 예산 안에서 수행하고, native smoke가 미실행이면 설치 준비 완료와 solver 실행 검증을 분리한다. 기존 build.sh lock/staging을 재사용하며 추가 build framework나 DAG 노드를 만들지 않는다.

한 개 node_record에 R/C 근거, 실제 명령·source/input/build identity, 모든 AC 상태, 누적 예산, 남은 최소 행동을 기록한다. 다른 노드가 필요한 새 요구는 기존 DAG 밖에 보존하고 현재 노드를 증식시키지 않는다.


---

# N11 — 공개 API·CLI·결과 schema·provenance·restart의 완결된 연구 실행

사용자가 하나의 명시적 요청으로 선택된 smooth/sharp solver를 실행하고, 결과·미수렴·기각·환경 실패를 구분해 보존하며, 같은 입력의 중단 실행을 안전하게 재개할 수 있게 한다.

**선행:** N02, N07, N10 · **요구사항:** REQ-N11
**현재 상태:** NOT_STARTED · 미래 수용조건은 모두 NOT_RUN.
**자동 계산 상한:** CPU 3600 s, wall 7200 s, workers 2, 후보 2개.
**노드 내부 상한:** repair episode 1개/생산적 수정 최대 3회, 동일 blind retry 최대 1회, 기본 검토 R6/C9와 material risk 추가 검토 최대 1회.

## 입력과 산출물

경로는 대상 solver 저장소 root 기준이다. source는 고정 C20의 출발 파일, upstream은 선행 노드가 생성할 산출물이다. 선행 구현이 바꾼 source는 해당 upstream receipt의 새 commit/tree를 함께 소비한다.

| 종류 | 소유자 | 경로 |
|---|---|---|
| source | C20 | `python_frontend/compose_cowling/__init__.py` |
| source | C20 | `python_frontend/compose_cowling/solver.py` |
| source | C20 | `python_frontend/compose_cowling/cli.py` |
| source | C20 | `python_frontend/compose_cowling/maxwell.py` |
| source | C20 | `python_frontend/compose_eos/native.py` |
| source | C20 | `python_frontend/compose_eos/stellar_cowling_native.py` |
| source | C20 | `oscillation_source/tools/atomic_io.py` |
| source | C20 | `oscillation_source/tools/runtime.py` |
| source | C20 | `scripts/run_c17_extended_density.py` |
| source | C20 | `python_frontend/tests/test_cowling_end_to_end.py` |
| source | C20 | `docs/COWLING_C20_NATIVE_TOV_PCHIP_20261123.md` |
| upstream | N02 | `artifacts/production/eos_source_conformance.json` |
| upstream | N07 | `artifacts/production/N07/mode_identity.json` |
| upstream | N10 | `artifacts/production/N10/build_manifest.json` |
| upstream | N01 | `specs/production/request_contract.json` |
| upstream | N01 | `specs/production/result_contract.json` |

**생성할 산출물 — 현재 PLANNED_NOT_CREATED**

- `python_frontend/compose_cowling/run_contract.py`
- `schemas/cowling_request.v1.schema.json`
- `schemas/cowling_result.v1.schema.json`
- `python_frontend/tests/production/test_public_solver_contract.py`
- `python_frontend/tests/production/test_run_provenance_restart.py`
- `docs/production/N11_API_CLI_AND_RESTART.md`
- `examples/production/smooth_request.json`
- `examples/production/sharp_request.json`
- `artifacts/production/N11/end_to_end_results.json`

**수정 소유 범위**

- `python_frontend/compose_cowling/__init__.py`
- `python_frontend/compose_cowling/solver.py`
- `python_frontend/compose_cowling/cli.py`
- `python_frontend/compose_cowling/maxwell.py`

## 수용조건

다음 명령·파일은 미래 구현 뒤 실행할 계약이다. 현재 준비 단계에서 실행한 것으로 읽지 않는다.

### AC-N11-01 — NOT_RUN

공개 Python API와 새로운 명시적 run CLI가 같은 request와 검증된 native backend를 사용하고 smooth/sharp 두 입력 모두에서 동일한 physical result와 mode identity를 반환한다. 기존 prepare/build-adapters/audit-direct/verify-existing의 동작과 saved-result 검증 의미는 유지한다.

**검증:** 미래 python -m pytest -q python_frontend/tests/production/test_public_solver_contract.py 실행; 새로 구현할 compose-cowling run --config examples/production/smooth_request.json --output-dir <new-dir> 및 sharp_request.json의 결과를 같은 Python request 실행과 비교한다. run subcommand는 현재 존재한다고 주장하지 않는다.

### AC-N11-02 — NOT_RUN

버전 있는 결과 schema가 execution status, scientific acceptance, mode label/identity evidence, 단위, closure, interface law, surface cutoff, input/config/source/build identity와 오차 지표를 분리한다. NaN/Infinity, 중복 JSON key, 지원하지 않는 schema version은 거부하며 미확정 물리량은 null과 이유로 보존한다.

**검증:** 미래 schema 및 test_public_solver_contract.py에서 accepted/unresolved/rejected/failed, invalid-unit, unsupported-closure, no-root, ambiguous-mode, nonfinite-output를 검사한다. N02/N07 acceptance 미충족 결과가 accepted로 직렬화되지 않는 assertion을 포함한다.

### AC-N11-03 — NOT_RUN

CLI exit는 전체 요청 수용 0, 요청/schema 오류 2, build/runtime 환경 실패 3, 과학·수치 미해결 또는 일부 case 실패 4로 고정한다. 실패 이유·native stdout/stderr·부분 결과를 보존하며 빈 출력이나 일부 성공을 전체 성공으로 변환하지 않는다.

**검증:** 미래 test_public_solver_contract.py에서 각 exit class와 혼합 batch를 subprocess로 검사한다. verify-existing는 recomputed_modes=0을 유지하며 그 성공을 새 적분 실행 evidence로 사용하지 않는다.

### AC-N11-04 — NOT_RUN

resume는 source/input/config/build 및 물리계약 identity가 모두 일치하고 commit marker가 있는 완료 case만 재사용한다. 중단된 case는 재실행하고 변경된 과학 의존성이 있는 case는 stale로 처리하며 원본 입력과 이전 실패 로그를 덮어쓰지 않는다.

**검증:** 미래 test_run_provenance_restart.py에서 interrupted-write, missing-artifact, input-change, tolerance-change, backend-change, identical-resume의 여섯 경우를 검사한다. 새로 구현할 compose-cowling resume --run-dir <run-dir>가 각 경우의 executed/reused/stale count를 정확히 반환해야 한다.

## 이론 연구 R1–R10

순서대로 수행하고, 재사용 가능한 식·계산은 source identity와 전제를 확인한 뒤 인용한다. R10에서 C1의 입력을 고정한다.

### R1. 목표와 연구 계약

연구자가 요구한 계산과 실제 계산이 같은 물리계임을 식별할 최소 request/result 계약을 정한다. N02의 EOS·단위 계약, N07의 모드 식별 계약, N10의 build identity를 연결하고 smooth/sharp 두 end-to-end 사례를 고정한다.

### R2. 원전·기존 근거 재사용

공개 solve_tov_star/solve_tov_sequence/solve_cowling_spectrum와 C20 연구용 native 경로, 기존 CLI 네 subcommand, atomic_io/runtime 기록 방식을 조사한다. public API가 연구 경로와 다른 backend로 우회하는 지점과 이미 재사용할 serialization·receipt 기능을 반환한다.

### R3. 전제와 주장 정합성

기존 status 문자열이 process 종료, numerical convergence, mode admission 중 무엇을 의미하는지 분해한다. 특히 verify-existing가 재적분하지 않는다는 계약을 보존하고, inherited report를 새 실행 근거로 읽는 모순과 schema의 단위·closure 누락을 식별한다.

### R4. 유한 후보 탐색

후보는 기존 public 함수에 versioned request adapter를 붙이는 방안과 하나의 run_request(request) 진입점을 추가하고 기존 함수를 wrapper로 유지하는 방안 두 개로 제한한다. 선택 기준은 backend 선택의 단일성, 기존 사용자의 호출 호환성, result schema 일관성이다.

### R5. 구성적 유도와 증명

동일 계산의 identity를 input bytes·config content·physics contract·source/build identity의 결합으로 정의하고 재사용의 충분조건을 명시한다. requested→running→completed→accepted와 completed→unresolved/rejected, runtime→failed의 상태 전이를 논증하여 execution success와 science acceptance의 혼동을 제거한다.

### R6. 독립 검증과 심사

부분 파일만 남은 중단, 결과 파일 삭제, EOS만 교체, tolerance만 변경, 이전 backend binary 재사용, ambiguity가 있는 모드의 serialization을 반례로 검토한다. 각 경우의 reuse/재실행/실패 결과를 상태표에 확정한다.

### R7. 판별 계산

최소 JSON 사례와 임시 artifact를 이용해 strict parse·schema version·commit marker·identity 변경을 경량 검산한다. 이 단계의 상태 전이 검사는 실제 smooth/sharp 적분과 구분하고, native 실행은 이후 C7에서 N10 artifact로 수행한다.

### R8. 과학적 결과 판정

public API/CLI의 versioning·exit codes·부분 성공 정책을 선택하고 외부에서 관찰 가능한 동작을 고정한다. 미수렴 결과를 숨기는 편의 동작은 채택하지 않으며 과학적으로 유효한 부분 결과와 전체 요청의 비수용 상태를 함께 반환한다.

### R9. 계산·구현 계약

CowlingRequest, RunResult, case receipt의 필드와 단위·enum·nullable 의미를 두 schema와 API 계약으로 옮긴다. run/resume CLI는 미래 구현 대상임을 표시하고 legacy subcommand의 compatibility test를 연결한다.

### R10. 연구 정리와 인계

schema 결정, 상태 전이, provenance dependency와 재개 예시를 N11 문서 하나로 정리한다. 요청과 실제 실행의 연결이 완성되는 조건을 C단계에 전달하고 전체 production-ready 여부는 N13에 남긴다.

## 코딩 연구 C1–C10

구현·시험의 실제 결과를 보존한다. 계획에 존재하는 test 이름과 실제 실행한 test를 구별한다.

### C1. 목표와 기준 결과

N02/N07/N10의 accepted artifact와 exact API signature를 받아 기존 사용자 호출을 characterization한다. 새 run/resume CLI와 result schema가 아직 구현되지 않았음을 baseline에 기록하고 둘의 완료조건을 분리한다.

### C2. 코드·수식·데이터 조사

solver.py·maxwell.py·stellar_cowling_native.py에서 실제 native 호출과 단위 변환 경로를 따라가고 cli.py의 saved-result 검증 경로를 표시한다. 한 canonical request가 어떤 EOS, background, root, identity 결과를 소비하는지 field-to-function 표를 만든다.

### C3. 알고리즘·수치 설계

run_contract.py를 작은 transport/validation 모듈로 설계하고 수치 연산을 새 Python 경로로 옮기지 않는다. strict JSON과 atomic write는 기존 atomic_io 기능을 재사용하며 기존 함수의 wrapper, structured errors, 새 CLI exit 정책을 명시한다.

### C4. 구현 소유권과 병렬화

API/schema와 CLI/restart test를 독립 작업으로 분담하되 request/result field의 소유자는 한 명으로 고정한다. 임시 출력 디렉터리와 workers<=2를 사용하고 동일 artifact 경로를 두 작업자가 수정하지 않게 한다.

### C5. 실제 구현

선택한 public adapter, versioned schema, run/resume subcommand와 atomic result receipt를 구현한다. invalid units·unsupported closure·no root·ambiguous mode·native failure를 명시적인 class로 보존하고 unknown schema version 및 nonfinite JSON을 거부한다.

### C6. 소프트웨어 검증과 디버깅

미래 test_public_solver_contract.py와 test_run_provenance_restart.py를 실행하고 exit code·부분 성공·중단 파일·stale invalidation을 검증한다. 기존 CLI test도 영향 범위에서 실행하여 verify-existing가 새 계산을 했다는 잘못된 receipt를 만들지 않는지 확인한다.

### C7. 물리·과학 검증

N02/N07에서 수용된 smooth/sharp 사례를 Python API와 새 CLI로 각각 실행한다. EOS/closure/surface/interface와 모드 식별 evidence가 끝까지 같고 N10 native artifact가 실제 호출되었는지 provenance로 확인한다.

### C8. 정확도·비용 검증

identical resume에서 실행된 case 수가 0이고 모든 결과가 적절한 재사용 근거를 갖는지 측정한다. 입력·tolerance·backend를 하나씩 변경했을 때 영향을 받는 case만 재실행되는지 확인하고 numerical outputs는 선행 N02/N07에서 수용한 동일요청 비교 기준으로 검사한다.

### C9. 독립 코드 검토

검토자는 accepted 결과의 필요조건, failed partial run의 보존, source/config/build identity 연결과 CLI exit의 일관성을 독립 확인한다. schema 누락이나 잘못된 reuse가 발견되면 해당 test와 경로만 수정한다.

### C10. 판정과 실행 인계

두 예제 request와 실제 API/CLI/resume 기록, 지원 schema 및 오류표를 저장한다. 모든 mandatory end-to-end acceptance가 충족된 경우에만 N11 pass_scoped를 기록하고 N12에 재현 가능한 campaign entrypoint를 전달한다.

## 종료·실패·재개

N02 또는 N07의 과학 계약이 blocked이면 해당 smooth/sharp case를 unresolved로 유지하고 API 성공으로 덮지 않는다. N10 환경 실패는 exit 3, scientific/numerical 비수용은 exit 4로 분리한다. identity가 달라진 완료 결과는 보존한 채 stale 처리하며 tolerance 완화·input 치환·silent backend fallback으로 PASS를 만들지 않는다. 새 기능은 현재 네 노드 외 DAG에 추가하지 않는다.

한 개 node_record에 R/C 근거, 실제 명령·source/input/build identity, 모든 AC 상태, 누적 예산, 남은 최소 행동을 기록한다. 다른 노드가 필요한 새 요구는 기존 DAG 밖에 보존하고 현재 노드를 증식시키지 않는다.


---

# N12 — 동일오차 성능과 한정된 배치 campaign

N09의 수치 정확도를 유지한 동일 smooth/sharp workload에서 계산·빌드·I/O 비용을 분리 측정하고, 재현 가능한 이득이 확인된 최적화만 선택하여 연구 배치 실행을 완성한다.

**선행:** N09, N11 · **요구사항:** REQ-N12
**현재 상태:** NOT_STARTED · 미래 수용조건은 모두 NOT_RUN.
**자동 계산 상한:** CPU 14400 s, wall 14400 s, workers 2, 후보 3개.
**노드 내부 상한:** repair episode 1개/생산적 수정 최대 3회, 동일 blind retry 최대 1회, 기본 검토 R6/C9와 material risk 추가 검토 최대 1회.

## 입력과 산출물

경로는 대상 solver 저장소 root 기준이다. source는 고정 C20의 출발 파일, upstream은 선행 노드가 생성할 산출물이다. 선행 구현이 바꾼 source는 해당 upstream receipt의 새 commit/tree를 함께 소비한다.

| 종류 | 소유자 | 경로 |
|---|---|---|
| source | C20 | `scripts/bench_c20_native_tov_pchip.sh` |
| source | C20 | `scripts/bench_c17_extended_parallel.sh` |
| source | C20 | `scripts/run_c17_extended_density.py` |
| source | C20 | `scripts/audit_c20_tov_migration.py` |
| source | C20 | `python_frontend/compose_eos/stellar_cowling_native.py` |
| source | C20 | `docs/COWLING_C20_NATIVE_TOV_PCHIP_20261123.md` |
| source | C20 | `python_frontend/tests/test_c20_native_tov_pchip.py` |
| source | C20 | `data/cowling_c17_extended_branch_20261122/REAL_P2_INITIAL/TIMING.txt` |
| source | C20 | `data/cowling_c17_extended_branch_20261122/REAL_P2_INITIAL/SCIENTIFIC.sha256` |
| source | C20 | `data/cowling_c20_native_tov_pchip_20261123/PERFORMANCE_FINAL.json` |
| upstream | N09 | `artifacts/production/N09/accuracy_matrix.json` |
| upstream | N11 | `artifacts/production/N11/end_to_end_results.json` |
| upstream | N10 | `artifacts/production/N10/build_manifest.json` |

**생성할 산출물 — 현재 PLANNED_NOT_CREATED**

- `examples/production/benchmark_campaign.json`
- `scripts/benchmark_production_solver.py`
- `python_frontend/tests/production/test_campaign_accounting.py`
- `artifacts/production/N12/timing_samples.json`
- `artifacts/production/N12/equal_error_comparison.json`
- `artifacts/production/N12/campaign_manifest.json`
- `docs/production/N12_PERFORMANCE_AND_BATCH_RESULTS.md`

**수정 소유 범위**

- `scripts/bench_c20_native_tov_pchip.sh`
- `scripts/run_c17_extended_density.py`

## 수용조건

다음 명령·파일은 미래 구현 뒤 실행할 계약이다. 현재 준비 단계에서 실행한 것으로 읽지 않는다.

### AC-N12-01 — NOT_RUN

baseline과 후보가 동일한 source-locked EOS·별·frequency 범위·mode identity·surface/interface law를 계산하고 모든 수용 결과가 N09 오차 예산을 충족한다. 미수렴·기각·ambiguous 결과를 삭제하여 workload나 속도를 유리하게 만들지 않는다.

**검증:** 미래 equal_error_comparison.json에서 요청 case 집합, 실제 case 집합, 수치 오차, mode status, raw candidate disposition을 대조한다. historical C20 40-star campaign과 새 고정 smooth/sharp 검증 cohort의 결과를 구분하며 N09가 허용하지 않은 error relaxation은 실패 처리한다.

### AC-N12-02 — NOT_RUN

cold build+run, prebuilt serial run, prebuilt 2-process run을 분리하고 동일 host에서 각 prebuilt configuration을 7회 측정한다. 각 반복의 wall/CPU/peak RSS·환경·동시 부하·실패를 보존하고 median, min/max 및 IQR로 변동을 제시한다. baseline과 최종 후보를 비교할 때는 각각 14개, 합계 28개 prebuilt samples를 보존한다.

**검증:** 미래 scripts/benchmark_production_solver.py가 timing_samples.json에 원자료 14개 이상과 cold-build 기록을 생성한다. thread 환경은 각 configuration에서 동일하게 고정하고 단일 최선 시간만 골라 speedup을 계산하지 않는다.

### AC-N12-03 — NOT_RUN

채택 후보는 정확도·scope·실패 분류를 보존하고 반복 측정에서 유의미한 비용 감소가 확인되어야 한다. 개선이 확인되지 않으면 baseline을 유지하고 측정 완료로 종료할 수 있지만 성능 향상이나 병렬 scaling 성공을 주장하지 않는다.

**검증:** 후보 최대 3개에 대해 변경 내용, equal-error 판정, raw timing, memory 및 채택/기각 사유를 표로 남긴다. C20의 1회 2.6194x 기록은 historical evidence로만 인용하고 새 host의 예상 성능으로 사용하지 않는다.

### AC-N12-04 — NOT_RUN

batch manifest는 요청된 모든 case의 accepted/unresolved/rejected/failed를 정확히 한 번 기록하고 1/2-process에서 같은 집합·과학 판정을 보존한다. 재시작은 N11 계약을 따르며 DVODE 동시 실행은 process 단위다.

**검증:** 미래 test_campaign_accounting.py에서 duplicate/missing case, worker failure, interrupted output, resumed run을 검사한다. 재실행 시 preserved failure와 reused/executed count를 검증하고 complete campaign을 일부 successful case로 축소하지 않는다.

## 이론 연구 R1–R10

순서대로 수행하고, 재사용 가능한 식·계산은 source identity와 전제를 확인한 뒤 인용한다. R10에서 C1의 입력을 고정한다.

### R1. 목표와 연구 계약

성능 비교의 목표를 같은 연구질문·같은 오차에서 소비되는 wall/CPU/memory로 정의한다. N09의 error budget과 N11 request/result 계약을 잠그고 smooth/sharp mandatory cohort, 비교할 serial/2-process configuration 및 측정 예산을 고정한다.

### R2. 원전·기존 근거 재사용

C20 report와 실제 tracked PERFORMANCE_FINAL.json, C17 timing/manifest, benchmark script를 읽어 workload·prebuild·process isolation·단일 반복의 한계를 추출한다. sparse checkout에서 제외되었던 파일을 repository 부재로 해석하지 않는다. historical raw timing은 보존하되 새 host의 성능은 새 실행으로 측정한다.

### R3. 전제와 주장 정합성

byte compatibility, candidate admission stability, selected-mode accuracy와 성능 claim이 서로 다른 조건임을 정리한다. C20 최초 이관의 44/287 admission 변화와 작은 frequency 차이를 근거로, 작은 state 오차만으로 동일 과학 판정을 가정하지 않는 비교 계약을 작성한다.

### R4. 유한 후보 탐색

후보는 기존 native 평가의 재사용, 동일 phase 안의 query batching, 독립 case의 process scheduling 세 종류로 제한한다. 새 물리 closure, 새로운 ODE 방법, error tolerance 완화, GPU 재작성은 현재 성능 노드의 후보로 추가하지 않는다.

### R5. 구성적 유도와 증명

총 비용을 build·EOS/background·mode shots/root/identity·I/O로 분해하고 각 후보가 줄일 수 있는 항을 설명한다. 입력 grid·phase boundary·mode continuation 의존을 유지하는 batching 및 reuse의 조건과 동일오차 판정식을 유도해 실행 비교표로 만든다.

### R6. 독립 검증과 심사

더 적은 candidate 평가, rejection 생략, warm cache 편향, nested BLAS threads, 실패 case 누락이 가짜 speedup을 만드는 반례를 검토한다. 비교할 작업량과 출력 집합이 같지 않으면 timing ratio를 과학적 성능 claim에서 제외한다.

### R7. 판별 계산

대표 smooth 하나와 sharp 하나를 이용한 짧은 profiling으로 실제 병목과 후보의 영향 범위를 판별한다. 계산 오차나 판정 변경이 나타난 후보는 원인과 재현 입력을 보존하고 나머지 후보·baseline 평가를 진행한다.

### R8. 과학적 결과 판정

동일오차를 만족한 후보 중 측정 변동을 고려해 비용 감소가 재현되는 것만 채택한다. 어떤 후보도 이득이 없으면 baseline 유지라는 명시적 결정을 내리고 추가 최적화 후보나 benchmark 노드를 자동 생성하지 않는다.

### R9. 계산·구현 계약

benchmark config의 case list, warmup, 반복 7회, resource capture, environment controls, comparison field를 구현 계약으로 확정한다. finite numerical accuracy, model approximation error, historical byte parity와 observed performance를 별도의 표에 기록하도록 지정한다.

### R10. 연구 정리와 인계

선택된 후보 또는 baseline, 측정 설계, fixed cohort, 실패·기각 보존 규칙과 예산을 N12 실행 packet으로 저장한다. 성능 향상 여부와 benchmark 수행 완료를 분리한 판정 기준을 C단계에 전달한다.

## 코딩 연구 C1–C10

구현·시험의 실제 결과를 보존한다. 계획에 존재하는 test 이름과 실제 실행한 test를 구별한다.

### C1. 목표와 기준 결과

N09의 accepted numerical settings와 N11의 실제 실행 interface를 받아 benchmark_campaign.json에 입력 identity와 모든 case key를 고정한다. 변경 전 baseline의 source/build hash 및 비교 profile을 기록한다.

### C2. 코드·수식·데이터 조사

기존 C17/C20 script의 prebuild, xargs process 수, thread 환경, output completion 검사와 timing 기록을 추적한다. 하나의 campaign runner에서 재사용할 부분을 선택하고 historical benchmark를 새로운 production claim과 혼합하지 않게 한다.

### C3. 알고리즘·수치 설계

측정 wrapper는 수치 kernel 외부에서 wall/CPU/RSS와 단계별 비용을 수집하도록 설계한다. worker별 별도 출력과 N11 atomic completion을 사용하고 측정용 instrumentation이 계산식을 바꾸지 않는지 minimal control을 정한다.

### C4. 구현 소유권과 병렬화

후보 최대 3개를 먼저 두 대표 case로 선별한 뒤 baseline과 채택 후보의 고정 campaign만 반복한다. workers=1/2, prebuilt 각 7회와 cold build 1회의 실행 순서를 교차 배치하고 전체 CPU·wall 예산을 넘기면 partial timing evidence로 종료한다. 반복 workload는 B03,B04,B05,B06,B09,B10,B11,B13의 8-case subset이며 historical 40-star campaign은 N13에 남긴다. baseline과 최종 후보가 다르면 1/2-process×7회씩 각각 측정하므로 총 28 samples, baseline 유지 시 14 samples다.

### C5. 실제 구현

benchmark_production_solver.py와 campaign accounting test를 구현하고 선택된 국소 최적화를 해당 기존 함수에 적용한다. numerical gate·profile sample·raw candidate retention을 성능을 위해 제거하지 않으며 전체 결과와 실패 rows를 유지한다.

### C6. 소프트웨어 검증과 디버깅

미래 test_campaign_accounting.py로 missing/duplicate case, worker failure, partial write, restart count를 검증한다. timing capture가 실패한 반복은 그 사실을 남기고 성공 시간으로 간주하지 않는다.

### C7. 물리·과학 검증

baseline과 후보의 smooth/sharp outputs를 N09 기준으로 비교하고 surface/interface/closure 및 mode identity가 보존되는지 검증한다. raw admission 변화가 있으면 threshold sensitivity와 최종 과학 판정 영향을 분리해 판정하며 작은 frequency 차이만으로 승인하지 않는다.

### C8. 정확도·비용 검증

고정된 7회 반복과 cold-build 실행을 실제 수행해 원시 timing, median/IQR, CPU와 peak RSS를 반환한다. speedup ratio에는 비교 configuration과 동일오차 evidence를 붙이고 확정할 수 없는 noise 수준의 차이는 improvement unresolved로 남긴다.

### C9. 독립 코드 검토

검토자는 동일 workload·오차·환경, 실패 case 회계, timing 표본 선택 및 process isolation을 확인한다. 성능 claim을 바꾸는 실제 누락만 교정하고 새로운 최적화 탐색으로 scope를 늘리지 않는다.

### C10. 판정과 실행 인계

campaign manifest, 모든 수치·시간 원자료, 채택/기각 결정과 재실행 명령을 보존한다. baseline을 유지해도 측정·회계 계약이 완결되면 N12를 scoped pass로 닫을 수 있고, 미달 mandatory numerical case가 있으면 N13에는 blocked를 전달한다.

## 종료·실패·재개

N09 동일오차 또는 N11 결과 회계가 깨진 후보의 timing은 성능 claim에서 제외한다. baseline 회귀를 고치는 생산적 수정만 현재 예산 안에서 허용하며 후보가 모두 기각되면 baseline 유지로 종료한다. 예산 초과·host 부하 불안정은 measured partial/blocked이며 외삽 speedup을 만들지 않는다. 일부 실패 case를 빼서 campaign 완료나 연구 성능 향상을 주장하지 않는다.

한 개 node_record에 R/C 근거, 실제 명령·source/input/build identity, 모든 AC 상태, 누적 예산, 남은 최소 행동을 기록한다. 다른 노드가 필요한 새 요구는 기존 DAG 밖에 보존하고 현재 노드를 증식시키지 않는다.


---

# N13 — 유한 release 판정·재현 packet·연구 사용예 완결

고정 DAG의 mandatory smooth와 sharp 연구 claim을 실제 증거로 판정하고, 설치·입력·실행·오차·실패 의미를 재현할 수 있는 한 개의 release candidate 또는 정확한 blocked handoff로 종료한다.

**선행:** N09, N11, N12 · **요구사항:** REQ-N13
**현재 상태:** NOT_STARTED · 미래 수용조건은 모두 NOT_RUN.
**자동 계산 상한:** CPU 7200 s, wall 10800 s, workers 2, 후보 1개.
**노드 내부 상한:** repair episode 1개/생산적 수정 최대 3회, 동일 blind retry 최대 1회, 기본 검토 R6/C9와 material risk 추가 검토 최대 1회.

## 입력과 산출물

경로는 대상 solver 저장소 root 기준이다. source는 고정 C20의 출발 파일, upstream은 선행 노드가 생성할 산출물이다. 선행 구현이 바꾼 source는 해당 upstream receipt의 새 commit/tree를 함께 소비한다.

| 종류 | 소유자 | 경로 |
|---|---|---|
| source | C20 | `README.md` |
| source | C20 | `pyproject.toml` |
| source | C20 | `docs/NS_COWLING_CLOUD_AGENT_DAG_20261112.md` |
| source | C20 | `docs/COWLING_C20_NATIVE_TOV_PCHIP_20261123.md` |
| source | C20 | `python_frontend/compose_cowling/cli.py` |
| source | C20 | `scripts/build_release_v1.py` |
| source | C20 | `oscillation_source/tools/atomic_io.py` |
| upstream | N09 | `artifacts/production/N09/accuracy_matrix.json` |
| upstream | N11 | `artifacts/production/N11/end_to_end_results.json` |
| upstream | N12 | `artifacts/production/N12/equal_error_comparison.json` |
| upstream | N12 | `artifacts/production/N12/campaign_manifest.json` |

**생성할 산출물 — 현재 PLANNED_NOT_CREATED**

- `docs/production/RESEARCH_SOLVER_USER_GUIDE.md`
- `docs/production/RELEASE_CLAIMS_AND_LIMITS.md`
- `docs/production/REPRODUCE_RELEASE.md`
- `artifacts/production/N13/release_manifest.json`
- `artifacts/production/N13/acceptance_matrix.json`
- `artifacts/production/N13/reproduction_results.json`
- `artifacts/production/N13/FINAL_HANDOFF.md`
- `dist/ns_cowling_production_candidate.zip`
- `artifacts/production/N13/final_40_star_replay.json`

**수정 소유 범위**

- `README.md`
- `scripts/build_release_v1.py`

## 수용조건

다음 명령·파일은 미래 구현 뒤 실행할 계약이다. 현재 준비 단계에서 실행한 것으로 읽지 않는다.

### AC-N13-01 — NOT_RUN

고정 DAG의 모든 필수 acceptance가 실제 근거를 가리키고 smooth 및 sharp 두 claim을 각각 충족한 경우에만 production-ready를 기록한다. mandatory fail/blocked/not_run가 하나라도 남으면 전체 release 판정은 blocked이며 성공한 부분 결과는 별도 scoped evidence로 보존한다.

**검증:** 미래 acceptance_matrix.json에서 requirement→node→acceptance→실행 command/log/source identity를 전수 연결하고 false-PASS negative case를 확인한다. 구조 검사 통과만으로 과학 acceptance를 채우지 않는다.

### AC-N13-02 — NOT_RUN

release candidate가 exact source/build/input/config identity, 실행 명령, 지원 profile, smooth/sharp 예제와 결과, failure catalog, numerical error budget, license/provenance를 포함한다. 실제 payload 내용과 manifest가 일치하며 source checkout 외 clean 설치에서 두 예제를 재현한다. 최종 40-star historical replay의 요청집합·raw candidates·80 branch decisions 및 모든 차이가 기록되어야 한다.

**검증:** 미래 dist archive를 별도 임시 디렉터리에 풀어 REPRODUCE_RELEASE.md의 설치·두 run·resume 명령을 실제 실행하고 reproduction_results.json에 종료코드·결과·identity를 기록한다. 결과의 numerical equivalence와 archive byte checksum을 분리한다.

### AC-N13-03 — NOT_RUN

사용 설명서가 cold equilibrium barotrope, nonrotating spherical star, ell=2 f/p1, Cowling approximation, finite surface와 지원 sharp endpoint를 정확히 명시한다. numerical uncertainty와 Cowling/closure/model error를 분리하고 damping·full-GR·finite-rate phase conversion 등 미구현 물리를 지원한다고 서술하지 않는다.

**검증:** 미래 RELEASE_CLAIMS_AND_LIMITS.md의 각 claim을 N09/N11/N12 evidence와 대조한다. 정상 예제, 잘못된 입력, mode unresolved, compiler 부재, resume의 결과와 exit code를 사용자 안내에서 확인한다.

### AC-N13-04 — NOT_RUN

기존 14개 노드와 고정 간선, node budgets, 완료·실패 상태를 보존하고 release 직전 신규 feature·review node를 생성하지 않는다. 새 요구는 현재 release와 분리된 future-scope 항목으로 기록하며 최종 handoff에 다음 한 행동 또는 종료 상태를 명시한다.

**검증:** 미래 DAG structural identity와 acceptance matrix를 비교하고 fixed node count 및 모든 terminal disposition을 확인한다. 미해결 blocker를 인접 packaging 문제로 계속 교체하지 않고 정확한 root cause와 최소 재개 입력/명령으로 종료한다.

## 이론 연구 R1–R10

순서대로 수행하고, 재사용 가능한 식·계산은 source identity와 전제를 확인한 뒤 인용한다. R10에서 C1의 입력을 고정한다.

### R1. 목표와 연구 계약

production-ready의 필요조건을 고정 mandatory smooth와 sharp claim, 수치 오차, mode identity, 설치·재현·사용 계약의 결합으로 정의한다. 일부 성공을 전체 완료로 승격하지 않는 release 판정표를 작성한다.

### R2. 원전·기존 근거 재사용

N09의 오차 evidence, N11의 API/CLI·provenance·restart evidence, N12의 campaign와 성능 evidence를 source identity가 유지된 범위에서 재사용한다. 기존 release_v1 문서와 historical DAG는 provenance·범위 비교에 사용하고 현재 실행 성공의 대체 근거로 사용하지 않는다.

### R3. 전제와 주장 정합성

논문/README의 물리 claim과 실제 solver scope를 대조한다. finite pressure cutoff, equilibrium sound speed, sharp slow/rapid endpoint, mode ambiguity, Cowling model error의 누락·과장 및 numerical tolerance와 observational accuracy의 혼동을 교정한다.

### R4. 유한 후보 탐색

release 경로는 기존 package·명령·artifact를 하나의 candidate로 묶는 단일 방안으로 고정한다. 새 기능과 새 backend는 추가하지 않으며 필수 결과가 미완료이면 candidate archive와 blocked handoff를 보존하는 동일 종료 경로를 사용한다.

### R5. 구성적 유도와 증명

각 최종 claim의 전제와 근거 의존성을 펼쳐서 어떤 ancestor acceptance가 해당 claim을 지지하는지 논증한다. production-ready를 모든 필수 acceptance의 conjunction으로 정의하고 blocked claim이 있어도 독립적으로 검증된 다른 claim의 근거가 소멸하지 않음을 구분한다.

### R6. 독립 검증과 심사

stale result, 잘못 묶인 input, 빌드만 성공한 package, 일부 case 누락, historical receipt 재사용을 release 반례로 점검한다. 현재 release를 실제로 무효화하는 결함과 차기 hardening 항목을 구별해 전자만 현 노드의 수정 대상으로 삼는다.

### R7. 판별 계산

release manifest에서 임의 대표 항목을 골라 source/config/input→실행→결과→claim 연결을 직접 따라간다. 내용의 완전성 검사를 수행하되 모든 과거 연구를 처음부터 재감사하지 않으며, 실제 clean reproduction은 C7/C8에 남긴다.

### R8. 과학적 결과 판정

전체 ready 또는 blocked를 evidence에 따라 판정하고 각 물리 claim의 확보 범위와 남은 의무를 명확히 한다. 성능 이득이 없어서 baseline을 유지한 사실은 숨기지 않으며, N12에서 검증된 재현성과 정확도 자체의 수용 여부와 구분한다.

### R9. 계산·구현 계약

사용 안내를 입력 준비→설치→smooth/sharp 실행→결과 해석→실패→resume 순으로 정식화한다. 식·단위·approximation·오차와 API 출력 field를 연결하고 최초 연구자가 같은 주장에 도달할 수 있는 정확한 예제를 제공한다.

### R10. 연구 정리와 인계

최종 claim table, fixed DAG terminal 상태, 소스·artifact identity와 다음 최소 행동을 한 handoff로 정리한다. 필수 scope가 완료되면 종료하고, blocker가 남으면 예산과 미실행 의무를 보존해 현재 epoch를 닫는다.

## 코딩 연구 C1–C10

구현·시험의 실제 결과를 보존한다. 계획에 존재하는 test 이름과 실제 실행한 test를 구별한다.

### C1. 목표와 기준 결과

N09/N11/N12의 정확한 source/build/input identity와 실제 test/campaign 결과를 release baseline으로 받는다. 하나라도 stale이면 해당 의존 evidence만 재생성 대상으로 표시하고 전체 검증을 무조건 재실행하지 않는다.

### C2. 코드·수식·데이터 조사

기존 README, pyproject, build_release_v1.py와 예제 경로를 조사해 현재 package 및 문서에 필요한 최소 변경을 정한다. historical artifact를 새 release output과 섞지 않도록 versioned candidate 경로를 고정한다.

### C3. 알고리즘·수치 설계

release manifest의 source/input/config/build/artifact/claim field와 내용 비교 방식을 설계한다. numerical result는 정당한 허용오차로, immutable input과 배포 파일은 정해진 byte/content identity로 확인하며 archive timestamp 차이를 과학 실패로 처리하지 않는다.

### C4. 구현 소유권과 병렬화

문서·manifest 조립과 clean reproduction을 분담하되 최종 acceptance 판정 소유자는 부모 한 명으로 고정한다. 최대 2개 worker와 정해진 예산에서 한 번의 package assembly, 한 번의 재현 검증, 필요한 targeted repair만 수행한다.

### C5. 실제 구현

사용 안내·claim/limits·재현 명령·acceptance matrix와 candidate archive를 완성한다. 기존 package 경로와 atomic receipt를 재사용하고 아직 하지 않은 native 실행·원격 게시·tag 생성은 completed로 기록하지 않는다.

### C6. 소프트웨어 검증과 디버깅

archive member·manifest 참조·schema·필수 license/source·명령 경로를 검사한다. false-PASS fixture를 acceptance 판정에 넣어 mandatory not_run/fail/blocked를 ready로 변환하지 못하는지 확인한다.

### C7. 물리·과학 검증

clean environment에서 설치한 candidate로 smooth와 sharp 예제를 실제 실행하고 N09 accuracy 및 N11 mode/status/provenance 계약을 검사한다. 두 claim 중 하나라도 수용되지 않으면 reproduction partial과 전체 release blocked를 기록한다.

### C8. 정확도·비용 검증

동일 profile에서 재실행과 interrupted-resume 예제를 수행하고 numerical outputs 및 artifact identity를 재현한다. N12 성능 원자료를 재사용하며 release 확인이라는 이유로 전체 benchmark를 반복하지 않는다. 이 단계에서 historical fixed 40-star/4440-shot campaign을 최종 source에 대해 한 번 replay하여 N00의 원기록과 비교한다. 변경된 input/source가 없는 원기록은 재감사하지 않고 80 tracked decisions와 raw candidates의 모든 차이를 보존한다.

### C9. 독립 코드 검토

검토자는 claim-to-evidence 연결, 두 물리 경로의 필수 수용 상태, clean install 결과와 사용자 명령을 한 번 검토한다. scope 내 실질 결함을 동일 repair episode에서 수정하고 선택적 개선은 release blocker로 추가하지 않는다.

### C10. 판정과 실행 인계

release_manifest·acceptance_matrix·재현 기록·archive와 FINAL_HANDOFF를 보존하고 전체 ready 또는 blocked를 명확히 보고한다. 현재 요청이 준비 범위라면 local release candidate로 종료하며, 원격 tag/push/publish는 실제로 별도 승인된 실행 범위에서만 수행하고 그 acknowledgement가 있을 때만 게시 완료로 기록한다.

## 종료·실패·재개

필수 smooth/sharp claim 중 하나라도 실패·미실행이면 전체 production-ready를 선언하지 않는다. 성공한 scoped 결과는 보존하고 source/input/환경/수치/이론/구현 blocker를 분류하여 한 개의 최소 재개 행동을 남긴다. release 직전 gate나 node를 증식하지 않으며 현재 작업의 실질 결함에 한정한 수정 episode 후 ready 또는 blocked로 종료한다.

한 개 node_record에 R/C 근거, 실제 명령·source/input/build identity, 모든 AC 상태, 누적 예산, 남은 최소 행동을 기록한다. 다른 노드가 필요한 새 요구는 기존 DAG 밖에 보존하고 현재 노드를 증식시키지 않는다.


---

# N00 첫 실행 packet

## 바로 시작할 범위

목표는 고정 C20 source와 입력, 기존 결과의 의미, 실제 실행환경을 확정하는 것이다. 물리모형이나 수치 kernel을 아직 바꾸지 않는다. 이 packet의 20단계는 `specs/nodes/N00.md`에 있다. 현재 준비 작업이 N00 전체를 이미 실행했다고 간주하지 않는다.

현재 준비된 solver checkout:

~~~text
/workspace/scratch/79b3e0f9a23d/NS_Cowling_C20
HEAD e51dadd132125f0c5389da8c92c50b84eeb524e8
tree 4cd3d48fc57b09b116455118a23a137bbbcec207
~~~

먼저 `SPEC.md`, `specs/plan.json`, `specs/source_lock.json`, N00 node spec, 기존 C20 report를 읽는다. 현 소스의 AGENTS/instructions가 추가되어 있으면 실제 파일을 읽어 적용하고 이 packet의 고정 물리 scope와 충돌 여부를 기록한다.

## 준비 검사 — 실제 존재하는 스크립트

아래의 두 경로를 실행환경에 맞게 설정한다. 현재 작업공간에서는 그대로 사용할 수 있다.

~~~bash
NS_PLAN_ROOT=/workspace/scratch/79b3e0f9a23d/NS_Cowling_Production_Pack_20261130
NS_SOLVER_ROOT=/workspace/scratch/79b3e0f9a23d/NS_Cowling_C20
python "$NS_PLAN_ROOT/scripts/validate_plan.py" \
  --negative-controls \
  --output "$NS_PLAN_ROOT/evidence/plan_validation_recheck.json"
python "$NS_PLAN_ROOT/scripts/preflight.py" \
  --repo "$NS_SOLVER_ROOT" \
  --output "$NS_PLAN_ROOT/evidence/preflight_recheck.json"
~~~

구조·source identity 검사 성공과 native 실행 가능성은 별도 필드다. 일반 preflight는 source가 맞으면 exit 0이며 runtime은 BLOCKED_ENV일 수 있다.

Native 환경을 필수 조건으로 검사하는 명령은 다음과 같다. 현재 환경에서는 gfortran이 없어 exit 3이 예상된다.

~~~bash
python "$NS_PLAN_ROOT/scripts/preflight.py" \
  --repo "$NS_SOLVER_ROOT" \
  --require-native \
  --output "$NS_PLAN_ROOT/evidence/preflight_native_recheck.json"
~~~

Compiler가 생겨도 실제 compile/link/native smoke 전에는 실행 검증 완료가 아니다. 기호 검산을 재현하려면 SymPy가 필요하며 이 검사도 solver 실행을 대신하지 않는다.

~~~bash
python "$NS_PLAN_ROOT/scripts/algebra_checks.py" \
  "$NS_PLAN_ROOT/evidence/algebra_recheck.json"
~~~

## 분리된 integration 작업 시작

현재 checkout은 exact C20에 detached되어 있고 소스 변경은 없다. 새 구현을 시작할 때 N00 C5 범위에서 별도 local branch를 만들 수 있다. 이미 같은 branch가 있거나 checkout에 변경이 있으면 덮어쓰지 말고 그 상태를 먼저 기록한다.

~~~bash
git -C "$NS_SOLVER_ROOT" status --short
git -C "$NS_SOLVER_ROOT" rev-parse HEAD HEAD^{tree}
git -C "$NS_SOLVER_ROOT" switch -c research/production-v1-20261130
~~~

원격 저장소가 필요한 다른 실행환경에서는 고정 SHA를 fetch해 별도 worktree를 준비한다. Default main이나 최신 donor branch를 묵시적으로 대체 baseline으로 쓰지 않는다. Source archive의 path/hash와 source input 목록은 source lock에 있으며, 일반 full checkout 대신 blob-filter/sparse checkout을 쓸 때는 해당 입력을 실제로 materialize한 뒤 preflight를 실행한다.

## 현재 실행 가능한 기준 검사

이 검사들은 기존 저장소에 실제 존재한다. 작업 디렉터리를 source checkout으로 바꾸고 환경변수를 해당 명령에만 적용한다.

~~~bash
cd "$NS_SOLVER_ROOT"
PYTHONPATH=python_frontend PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest -q \
  python_frontend/tests/test_stellar_sharp.py \
  python_frontend/tests/test_cowling_mode_continuation_20261119.py
PYTHONPATH=python_frontend PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest -q \
  python_frontend/tests/test_c17_original_science.py
~~~

이번 준비에서는 각각 14 passed와 7 passed였다. 첫 묶음은 Python reference/continuation, 두 번째는 기록 검사다. Native solver 재계산이나 전체 40-star 검증으로 집계하지 않는다.

## Native 환경이 준비된 뒤의 최소 다음 계산

Gfortran, 실제 BLAS link, 필요한 Python dependencies가 확보되면 기존 C20 두-anchor 경로부터 실행한다. 이 명령은 repository에 있는 실제 test이지만 **이번 준비 환경에서는 NOT_RUN**이다.

~~~bash
PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest -q \
  python_frontend/tests/test_c20_native_tov_pchip.py \
  -k original_tov_and_cowling_build_without_scipy_pchip
~~~

이 test는 두 원 source의 native TOV/geometry 구성과 side contract를 검증한다. 완전한 f/p1 anchor replay는 N00의 bounded wrapper에서 추가하여 값·raw candidate·mode status를 보존한다. 존재하지 않는 새 CLI를 기존 명령처럼 호출하지 않는다.

N00 R1–R10 → C1–C10을 마치며 `templates/node_record.json` 하나에 단계별 실제 근거를 채운다. N00의 source/환경 확인은 환경 blocker를 정확히 기록한 채 scoped 종료할 수 있지만 native scientific replay는 별도 blocked 상태다. N01은 이론 계약을 시작할 수 있고 N10은 설치 결함을 고칠 수 있다. 그 후 실제 native 실행을 요구하는 acceptance는 환경이 준비될 때까지 PASS로 만들지 않는다.

## 끝낼 때 반드시 남길 내용

- 실제 source/input/build identity, 명령, 환경, exit code와 로그.
- 재사용한 historical evidence와 새로 실행한 결과의 구분.
- source/physics, numerical, implementation, runtime/environment 오류 중 정확한 분류.
- 고정 예산 사용량과 해결되지 않은 최소 의무.
- 다음 기존 노드 또는 환경을 갖춘 뒤 재실행할 한 명령.

원격 push/merge/publish와 전체 solver 구현은 이 계획 준비에서 실행하지 않았다. 이후 구현 요청을 받으면 이 packet에서 시작하며 동일한 준비 감사를 반복할 필요가 없다.


---

# 이번 준비 결과의 재현과 한계

## 실제 환경

Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0. Pytest 9.2.0, build 1.6.1을 설치하여 검사했다. 실제 compiler/library 발견 정보는 `evidence/preflight.json`이 권위 있는 실행 기록이다. Gfortran은 없다. 과거 C20의 Python 3.12.3/NumPy 2.4.2/gfortran 13.3.0 환경과 현재 환경을 동일하다고 간주하지 않는다.

## 준비에서 수행한 명령

source checkout에서:

~~~bash
PYTHONPATH=python_frontend PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest -q \
  python_frontend/tests/test_stellar_sharp.py \
  python_frontend/tests/test_cowling_mode_continuation_20261119.py
PYTHONPATH=python_frontend PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest -q \
  python_frontend/tests/test_c17_original_science.py
PYTHONPATH=python_frontend PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest --collect-only -q \
  python_frontend/tests/test_c20_native_tov_pchip.py \
  python_frontend/tests/test_c17_original_science.py
python -m build --wheel --no-isolation --outdir \
  /workspace/scratch/79b3e0f9a23d/validation/wheels
~~~

결과는 14 passed, 7 passed, 29 collected, wheel build success다. 위 collection 29개 중 native tests가 실행된 것은 아니다.

Wheel은 별도 target에 `pip --no-deps --target`으로 설치한 뒤 checkout 밖에서 module을 import했다. `compose_eos.stellar_cowling_native._ROOT`가 `/workspace/scratch/79b3e0f9a23d/validation`을 가리켰고 `_SOURCES`의 18개 파일이 모두 없었다. `_native_library()`는 source-unavailable RuntimeError를 냈다. Wheel의 ODEPACK 및 nested modes members도 0개였다. 상세 경로와 실제 exception은 `evidence/installed_probe.json`에 있다.

이 실패는 compiler를 설치하기 전에도 재현되므로 설치 payload/resource resolution 결함과 compiler 부재를 분리할 수 있다. Wheel build 명령은 성공했지만 설치한 native solver 실행은 성공하지 않았다. 기대한 실패를 재현한 probe의 성공 exit를 solver 성공으로 바꾸지 않는다.

Gfortran 설치 시도는 dpkg lock에 대한 호스트 권한 오류로 실패했다. 이를 자동 승인 심사의 거절이나 물리·수치 실패로 분류하지 않는다. 우회 설치나 시스템 권한 변경은 수행하지 않았다.

## 실행팩 검증

packet root에서:

~~~bash
python scripts/validate_plan.py --negative-controls --output evidence/plan_validation.json
python scripts/preflight.py \
  --repo /workspace/scratch/79b3e0f9a23d/NS_Cowling_C20 \
  --output evidence/preflight.json
python scripts/preflight.py \
  --repo /workspace/scratch/79b3e0f9a23d/NS_Cowling_C20 \
  --require-native --output evidence/preflight_require_native.json
python scripts/algebra_checks.py evidence/algebra_checks.json
~~~

첫째 명령은 구조·참조·lock 검사이고, cycle/extra node/missing stage/unbacked PASS의 네 negative control이 실제로 거부되어야 한다. 둘째 명령의 exit 0은 source 검사 성공이고 runtime BLOCKED_ENV와 양립한다. 셋째는 현재 exit 3이어야 한다. 넷째는 18개 정확한 대수 identity를 검사한다.

Scientific targets와 benchmark input bytes는 lock으로 고정한다. 구조 validator가 근거 파일의 수학적 충분성이나 로그의 물리적 의미를 자동 판단한다고 주장하지 않는다.

## 실험 기록과 파일 보존

`evidence/preparation_summary.json`, 개별 로그, `evidence/historical/`의 원보고서 사본은 서로 다른 근거층이다. 과거 40-star 과학 결과를 이번 host에서 재계산한 것으로 표기하지 않는다. Historical JSON에 남은 과거 /tmp 경로는 당시 provenance이며 현재 재현 가능한 payload 위치를 보장하지 않는다. 필요한 원과학 파일은 고정 repository의 source 입력으로 읽거나 N13에서 정확한 입력을 재생한다.

재현할 때 달라질 수 있는 host/path/timing은 receipt에 기록한다. Source input·계약·DAG identity는 임의로 바꾸지 않는다. 준비 packet에 깨진 wheel binary나 큰 EOS archive를 넣지 않았으며 각각 exact source와 재현 명령, source archive lock으로 연결했다.
