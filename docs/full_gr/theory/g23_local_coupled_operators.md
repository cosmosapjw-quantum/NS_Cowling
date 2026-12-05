# G23 후속 연구: 회전별 결합 연산자와 모드 추적

기준 커밋은 2b68365291a4cbf50eb32a87f006e05a193e2261이다.
동결 DAG의 G21-02/03이 부분 완료 상태이므로 G23은 의존조건이 남은
상태에서 개발 가능한 부분을 실제 계산했다. 목표는 기존 G23의
구면 극성 계량 복원, 실제 회전별의 Tensor–Euler 연산자 조립,
그리고 독립적인 유한 회전 모드 검산을 진전시키는 것이다.

## 실제 회전별의 내부와 외부

G22 BU0/BU4/BU8의 매끄러운 내부에서 열 13개(계량 10개,
공간 유체 변위 3개)를 대상으로 원래 Einstein–Euler 행, Lorenz
reduced Einstein–Euler 행, 네 gauge 행을 각각 계산했다.
\(W=\omega r_e/c\)인 복소 Fourier 주파수에서 다항식
\(A_0+WA_1+W^2A_2\)로 재구성하고, 비선형 Einstein 텐서와
유체 baryon current의 유한 물질사상으로 선형화의 계수와 부호를
검산했다. 20개의 국소 행렬에서 원래 \(A_2\)의 계수 rank는 9,
Lorenz-reduced \(A_2\)의 rank는 13이었다. Gauge 방정식은 주파수에
선형이다. 복소 주파수 재구성 상대차는 \(3.3\times10^{-15}\) 이하,
비선형 Einstein 및 유체 응력 차분과의 최대 차이는 각각
\(9.84\times10^{-9},2.0\times10^{-6}\)이다.

실제 평형장의 국소 Einstein 잔차는 남아 있다. 순수 gauge 변위
\(h=\mathcal L_v g,\xi=-v\)에서 \(E'[h,\xi]=\mathcal L_v E_0\)로
배경 오차가 gauge 검사에 들어온다. BU8_401의 한 내부 점에서는
스텐실을 절반으로 줄여도 직접 gauge 잔차가 약 .0088인데,
\(\mathcal L_v E_0\)를 제거한 차이는 \(2.50\times10^{-4}\)에서
\(1.95\times10^{-5}\)로 감소했다.
[내부 계산·행렬](../../../artifacts/full_gr/G23_next/interior/README.md)

진공 외부에서는 실제 BU8 multipole metric의 Lorenz tensor 행을
구성했다. 공간 미분 jet 6종과 계량 성분 10개를 사용해
파동 행과 네 gauge 행의 주파수 계수를 산출했다. 24개 조합의
복소 주파수 재구성 상대차는 \(5.81\times10^{-16}\) 이하였다.
비선형 Einstein 텐서 차분과의 직접 비교에서 가장 작은 스텐실의
실제 회전별 오차는 \(9.04\times10^{-9}\) 이하였으며, 순수 gauge
잔차도 수치 Ricci 결함의 Lie 미분으로 상당 부분 설명된다.
[외부 계산](../../../artifacts/full_gr/G23_next/tensor/README.md)

두 행렬은 실제 회전별 위의 국소 계산이다. 전역 정칙 기저,
움직이는 별 표면 및 복소 외향 방사 접합은 앞으로 조립해야 한다.

## 구면 극성 full GR

BU0 \(m=2,\ell=2\)의 \(f,p_1\) 복소 모드를 LD 변수로 독립적으로
다시 적분하고, \(0.12\le r/R\le0.90\)에서 gauge 생성 벡터의
경계값 문제를 풀어 Lorenz gauge의 계량과 유체 변위를 구성했다.
두 고유주파수는 기존 값과 \(3\times10^{-7}\) Hz 이내에서 일치했다.

| 모드 | 최대 Lorenz 잔차 | 최대 Einstein–fluid 상대 잔차 |
|---|---:|---:|
| \(f\) | \(4.74\times10^{-9}\) | \(7.34\times10^{-9}\) |
| \(p_1\) | \(5.75\times10^{-9}\) | \(5.17\times10^{-9}\) |

이는 물질과 계량이 결합된 구면 극성 대조군을 제공한다.
중심과 자유표면을 통과해 외향해까지 이어지는 gauge 생성 벡터는
별도의 경계 의무다.
[극성 고유함수](../../../artifacts/full_gr/G23_next/polar/README.md)

## 고속회전 압력 모드의 물리 검산

축대칭 준방사 \(F\) 모드의 구면 완전 GR 주파수를 독립 Ritz와
shooting으로 계산했다. BU0의 \(F\) 주파수는 1442.513049 Hz였다.
Font의 구면 주파수 offset 근사를 9개 회전별에 적용했을 때 원 논문의
완전 GR 준방사 주파수와 최대 27.50 Hz(2.04%) 차이를 보였다.
그러나 같은 보정을 \(m=0\) 사중극 \(f\) 가지에 적용한 BU7 값은
1402.42 Hz이며 Zink 등의 1694±35 Hz와 약 292 Hz 차이가 났다.
근사의 유효성이 모드별로 다름을 수치로 확인했다.
[비교와 원전](../../../artifacts/full_gr/G23_next/reference/README.md)
[Font et al.](https://arxiv.org/abs/gr-qc/0110047)
[Zink et al.](https://arxiv.org/abs/1003.0779)

실제 고속 회전 평형에서 \(m=2\) Cowling 압력 모드도 signed
quadratic pencil과 시간 적분으로 계산하고, 회전율에 따라
고유함수를 추적했다. BU8에서 반대회전 가지의 inertial frequency는
차수 8,10,12에서 각각 −7.253, −7.276, −7.272 Hz이고,
마지막 회전율 단계의 제곱 겹침은 .996 이상이다.
순회전 가지의 같은 계산은 +2459, +2701, +2685 Hz로 갈라져
빠른 회전에서 가지 식별이 열려 있다. 동일 공간 약형의 독립
시간 적분은 국소 압력 character와 모드 주파수의 비교를 제공한다.
완전 GR의 독립 KK20 부호 있는 자료에서는 BU7/8 사이에 반대회전
가지의 inertial 주파수 부호 변화가 나타난다. 해당 두 점의 조건부
선형 보간은 축비 .64510이며, Cowling 근사는 BU8에서도 약 −7 Hz다.
이는 동일 모드의 회전 보정과 CFS 중립점 추정에 동적 계량의 중요성을
보여준다. 성장률과 중립점의 오차 상한은 아직 계산되지 않았다. [비축대칭 모드와 판정](../../../artifacts/full_gr/G23_next/modes/README.md)

## 판정 및 인계

AC-G23-01에는 구면 full-GR 극성 annulus Lorenz 자료가 추가되었다.
AC-G23-02에는 실제 회전별의 비축대칭 Cowling 계산과 같은
배경의 문헌 대조가 추가되었다. AC-G23-03에는 내부 및 실제
외부 국소 결합 주파수 연산자 검산, AC-G23-04에는 국소 rank 및
gauge 잔차와 유한 trial space에서의 모드 추적 자료가 추가되었다.
G21의 주파수 기준 및 완전 GR 회전 3차 응답, G23의 전역 coupled
Galerkin 시스템 및 복소 외향 경계, 물리 pole count와 독립적인
완전 GR 시간 진화 검증을 완료조건으로 유지한다.
회전별 full-GR 복소 고유극점 승인 목록은 비어 있으며
정본 G23 상태는 BLOCKED_DEPENDENCY이다.
