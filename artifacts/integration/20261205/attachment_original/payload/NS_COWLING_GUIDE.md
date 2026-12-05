# NS_COWLING: stellar source integration, 2026-12-05

이 패키지는 NS_Cowling의 최신 committed full-GR 기반, RKTE Internal15 추가 모듈, AngularNC 확장, 기존 NS_URCA_01의 C++ analytic benchmark를 한 설치물에 담는다. 원래 Python API 이름 `compose_eos`, `compose_cowling`, `compose_modes`를 그대로 제공한다. 원본의 물리 식, 적분·근 탐색 tolerance 및 production qualification guard는 바꾸지 않았다.

## 설치와 바로 실행하는 예제

검증한 native 환경은 Linux x86_64, Python 3.12.3, NumPy 2.4.2, SciPy 1.17.0, GNU Fortran 13.3.0이다. 패키지 의존성은 Python 3.11 이상, NumPy 2.0 이상, SciPy 1.15 이상, mpmath, pytest다. 네이티브 계산에는 `gfortran`, C++17 compiler, BLAS/LAPACK 개발 라이브러리, `bash`, `flock`, `nm`, `ldd`가 필요하다. 다른 환경의 설치 가능성과 원래 production profile의 qualification은 구별한다.

```bash
unzip RKTE_NS_COWLING_2026.12.5.zip
cd rkte-ns-cowling-2026.12.5
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
rkte-ns-cowling doctor
rkte-ns-cowling init ../ns_experiment
rkte-ns-cowling check --workdir ../ns_experiment
```

`check`는 native EOS/Cowling/full-GR library와 C++ kernel을 실제 빌드한 뒤 아래의 한정된 검사를 실행한다. 첫 native compile 이후에는 원본의 source/flags/compiler/link-library/ABI identity cache를 사용한다. 설치된 파일 안에 결과를 기록하지 않으며 실험 디렉터리와 native cache를 사용한다. 분석용 plotting 도구는 필요할 때 `python -m pip install '.[analysis]'`로 추가한다.

### 원래 설치 API로 EOS → TOV → Cowling f mode 계산

다음 예제는 이 패키지에 포함된 원래 polytrope regression의 EOS와 수치 control을 이용한다. Python import를 위해 checkout이나 `PYTHONPATH`를 끼워 넣지 않는다.

```bash
cd ../ns_experiment
python examples/installed_polytrope.py
```

예제의 핵심 API 호출은 다음과 같다. 전체 실행 파일에는 `AnalyticGamma2Polytrope`의 정확한 정의도 포함되어 있다.

```python
from compose_eos.stellar_background import solve_background
from compose_eos.stellar_cowling import CowlingSettings, solve_mode

eos = AnalyticGamma2Polytrope()
star = solve_background(
    eos, 0.4, backend="fortran_dvode", native_samples=8193,
    surface_h=1e-4, rtol=1e-10, atol=1e-12, max_step_h=0.002,
)
mode = solve_mode(
    star, [1594.59, 1693.7],
    CowlingSettings(surface_h=1e-4, rtol=1e-9, atol=1e-12),
    backend="fortran_dvode", native_samples=8193, profile_points=240,
)
print(star.mass_msun, star.radius_km, mode["frequency_hz"])
```

이 EOS는 `P=K n²`, `ε=m_b n+K n²`, `m_b=939 MeV`, `K=400 MeV fm³`이며 `n`은 fm⁻³, `P, ε`는 MeV fm⁻³이다. `h=ln(1+2Kn/m_b)`이고 `c_s²/c²=2Kn/(m_b+2Kn)`이다. 계산은 `n_c=0.4 fm⁻³`, 유한 양의 표면 cutoff `h=10⁻⁴`, 비회전 구대칭 TOV와 고정 metric Cowling 섭동을 사용한다. 출력 JSON은 설치된 `compose_eos.__file__`, 질량, 반지름, f-mode 주파수와 W/V node 수를 표시한다. 이것은 핵물질의 관측 적합이나 RKTE finite-rate/full-GR 결합모드 계산이 아니다.

원래 CompOSE reader와 native EOS verifier도 그대로 사용할 수 있다. 동봉된 300-point cold table을 쓰는 예는 다음과 같다.

```bash
compose-eos read fortran_eos/test_roundtrip/written
compose-eos verify fortran_eos/test_roundtrip/written --json eos_check.json
```

`C1–C6/C10/C11`이 원래 native hard gate다. `C7–C9`는 finite-difference 진단이며, 전체 hard gate 통과를 이 세 미분 진단의 0 오차나 연속체 검증으로 해석하면 안 된다.

## 실행 경로

| 경로 | 기능 | 입력과 범위 |
|---|---|---|
| `compose-eos` 또는 launcher의 `eos` | native EOS read/verify/normalize 및 명시적 model generation | 실제 CompOSE directory 또는 scoped generation 입력 |
| `compose-cowling` 또는 `cowling` | 원래 prepare/adapter/audit/run/resume CLI | production run은 matching source receipt와 원래 N10 profile gate를 유지 |
| `compose-modes` 또는 `modes` | full-GR request/run/resume/inspect | 원래 JSON request contract와 native/operator budget 유지 |
| `rkte-bridge` | 원래 source-locked M2/M3 background/mode/optical bridge | 4.4 MB exact source archive 동봉; 전체 campaign은 기본 check에 포함하지 않음 |
| `rkte-internal-validation` | 원래 Internal03 comparison route | historical baseline JSON은 비교 입력으로 표시; 새 계산으로 집계하지 않음 |
| `rkte-check`, `stellar-check`, `full-gr-check` | 지정한 finite-domain 원본 tests | 각 경우 missing input으로 skip되면 driver는 실패 처리 |
| `legacy-solver` | 독립 NS_URCA_01 C++ kernel | 원래 HHJ/reactive-TOV analytic benchmark |
| `integration-identity` | 세 source commit과 manifest SHA 표시 | composite export에 가상의 단일 Git HEAD를 부여하지 않음 |

```bash
rkte-ns-cowling run --workdir ../ns_experiment eos -- --help
rkte-ns-cowling run --workdir ../ns_experiment modes -- --help
rkte-ns-cowling run --workdir ../ns_experiment integration-identity
rkte-ns-cowling run --workdir ../ns_experiment legacy-solver -- test
```

`compose-cowling run`에는 원래의 matching source-receipt 요구와 N10의 구체적 runtime profile gate가 있다. 일반 설치를 했다는 이유로 이 gate를 우회하지 않는다. 따라서 generic environment에서는 이 production CLI가 중단될 수 있다. 바로 재현할 수 있는 native TOV/Cowling 경로는 위의 `examples/installed_polytrope.py`와 원래 API다. `compose-modes source-receipt` 또한 원래대로 matching Git checkout을 요구한다. 패키지의 composite provenance는 별도 `integration-identity` 및 manifest가 담당한다.

기존 `COMPOSE_EOS_FORTRAN_ROOT`, `COMPOSE_EOS_NATIVE_CACHE` override는 유지한다. full-GR source의 명시적 override는 `COMPOSE_MODES_SOURCE_ROOT`다. 설치 API는 override가 없으면 이 distribution의 payload를 읽고, upstream native builder는 source snapshot을 사용자 cache에 만들어 컴파일한다. `compose_eos` 같은 package 이름을 다른 distribution이 이미 소유한다면 별도 가상환경을 사용하는 편이 재현성이 좋다.

## 코드 계보와 병합의 의미

| 역할 | 실제 commit |
|---|---|
| 최신 committed full-GR base, 공통 stellar API, EOS/Fortran source | `69da77d85c3791554d1e9ac7d934e2a59aa53f55` |
| RKTE Internal15 추가 API와 원본 tests | `14cd0251a39669d39ebb8287e8a1aaf162f6cedf` |
| `rkte_nc_angular`, angular tests, `rkte_nc_transport`의 optional angular_blocks | `9722ccc275c8565577097db164d608e953b51f71` |
| 독립 legacy analytic benchmark | `RKTE_NS_URCA_01_Code_Package.zip`, SHA-256 `bfebfebc20f0639441b1f3456df6849de5031136cc070f598ae039c72d364591` |

원격의 dirty working branch는 변경하지 않았다. `INTEGRATION_SOURCE_MANIFEST.json`에는 2,354개 선택된 Git source/document/config 파일 각각의 parent commit, Git blob SHA-1, SHA-256, 원래 path와 채택 위치가 있다. full-GR base의 공통 파일을 우선하며, Internal15의 추가 코드를 병합했다. AngularNC transport 확장만 명시적으로 우선 적용했다. 채택하지 않은 서로 다른 내용은 `upstream_variants/`에 보존한다. `PORTABLE_CHANGES.json`은 12개 파일의 설치 경로·composite provenance 수정 전후 SHA를 담는다.

`legacy_ns_urca/`는 독립 benchmark다. 최신 full-GR은 원래 canonical `exp(-iωt)` convention을, legacy NS_URCA는 원래 `exp(+iωt)` convention을 유지한다. 같은 디렉터리에 있다는 이유로 damping 부호·주파수 단위·물질 closure를 자동 변환하거나 같다고 간주하지 않는다. metric signature는 `(-,+,+,+)`를 유지하며 각 모듈의 원래 dimensional constants와 unit converter를 사용한다.

## 실제 실행한 검사와 한계

`source_validation/`의 command/stdout/stderr/receipt는 새로 조합한 exact source에서 수행한 실행이다. 완성된 ZIP을 별도 환경에 설치한 후의 검증은 배포 전체의 별도 installation receipt로 제공한다. source-copy 검사와 설치된 artifact의 검사를 혼합해서 집계하지 않는다.

| 검증 | 실제 실행 범위 |
|---|---|
| 네이티브 빌드 | Fortran EOS/Cowling/full-GR, C++ Helmholtz evaluator |
| TOV/Cowling | 원래 analytic-polytrope tests 3개: Python/native M–R 및 f/p1 parity |
| RKTE | Internal09–15 + AngularNC 원본 finite-domain tests 46개; 저장 campaign-result 검사 3개는 제외 |
| FullGR | 원래 convention, analytic-background operator, contact·coupling-contract tests 153개 |
| EOS | 300-point 실제 native reader/verifier; hard gates와 derivative diagnostics 분리 |
| Legacy | 원래 NS_URCA analytic kernel의 built-in tests |

SFHo 입력 `sfho_slices.npy`와 `beta_slices.json`, Internal11 `N192_K12_U20.npz`, 원래 Internal12 stellar blocks/certificate를 동봉한다. 이들은 source-locked **입력**이다. 이 입력에 대한 새 solver 실행은 검증으로 기록하지만 입력 파일 자체를 새로 계산한 결과라고 부르지 않는다. `MODEL_INPUT_MANIFEST.json`, `EXTRA_INPUT_MANIFEST.json`, `ANCHOR_INPUT_MANIFEST.json`이 추가 입력의 identity를 기록한다.

전체 390-EOS corpus, 거대한 raw SFHo grid, 모든 저장 trajectory 및 긴 full-spectrum campaign을 배포하거나 재실행한 것은 아니다. 이 source-dependent campaign에는 원래의 정확한 데이터가 추가로 필요할 수 있다. 여러 API의 공동 설치, bounded tests 통과, 같은 source tree의 사용은 새 fullGR–RKTE dynamical closure, full finite-rate stellar pole 또는 모든 parameter regime의 안정성을 증명하지 않는다.

기존 NS_URCA archive의 `results/`에 있던 과거 생성물 568개(81.45 MB)는 설치 payload에서 제외하고 각 파일의 이름·크기·SHA-256을 `LEGACY_HISTORICAL_OUTPUT_CENSUS.json`에 보존했다. 원본 archive와 코드 자체는 보존되어 있고, 원래 solver와 `run.sh`로 결과를 재생성할 수 있다. 이 조치는 코드·입력의 제거가 아니라 이미 생성된 출력의 중복 배포를 줄인 것이다.
