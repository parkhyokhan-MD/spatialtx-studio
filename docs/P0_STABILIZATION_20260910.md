# v0.68-dev P0 안정화 최종 보고

검증 기준: 2026-09-09 v0.68-dev. 작업 완료: 2026-09-10. 공개 버전은 `0.68-dev` 그대로이며 GitHub commit/push/tag/Release/remote 변경은 하지 않았다. 별도 `SpatialTX_Studio_Desktop_v0_68_dev_P0` 소스에서 작업했고 이전 ZIP과 소스는 보존했다. 이 문서는 9월 9일 개발판 보고서에 대한 P0 후속 기록이다.

## 1–2. 확인된 원인과 수정 파일

`reliability/exports.py:build_pair_summary`는 D와 CA_fraction만 eligibility를 확인하고 B/A/CA_strength는 `True`로 통과시켰다. 호출된 `_bootstrap_delta_ci`와 `_label_permutation_p`는 유한값 2개만 있어도 계산했다. 따라서 pair/input QC FAIL이어도 A와 CA_strength의 CI/p/FDR이 생성됐다.

두 부가 경로도 확인했다. `_legacy_balance_bh_fdr_compatibility`는 signed 입력으로 재구성한 호환 family의 companion p를 count만으로 허용했고, `dependence.compute_axis_dependence`는 Direction만 source support를 검사하고 다른 지표는 `all([])=True`로 통과시켰다. 공통 스팟 비율도 검사하지 않았다.

실제 수정 범위:

| 파일 | 함수/변경 |
|---|---|
| `spatialtx_desktop/reliability/support.py` (신규) | `support_state`, `metric_support`: 지표별 마스크·분모·PASS/CAUTION/FAIL |
| `spatialtx_desktop/reliability/exports.py` | `build_metric_qc_table`, `build_pair_summary`, `_legacy_balance_bh_fdr_compatibility`, `write_reliability_sidecars`, `plot_dependence_heatmap` |
| `spatialtx_desktop/reliability/dependence.py` | `bh_adjust`, `compute_axis_dependence`, `direction_dependence_matrix`, 신규 `canonical_dependence_table` |
| `spatialtx_desktop/reliability/models.py` | 내부 Reliability schema만 갱신 |
| `spatialtx_desktop/comparative/multi_pair.py` | 축 계산에 pair/role 전달, P0 gate 메타데이터 설명 |
| 테스트 | 신규 `tests/test_p0_reliability.py`; 기존 `test_reliability_layer.py`의 내부 schema 기대 문자열 1곳 갱신 |

계산식이 있는 `core.py`, `workflow.py`, strict audit의 `audit.py`, 신규 H/V의 `context_dependence.py`와 `context_exports.py`, GUI는 수정하지 않았다. 기존 246개 테스트를 삭제하거나 완화하지 않았고 내부 schema 문자열 기대값만 변경했다.

## 3–5. 실제 마스크, 분모와 계산 경로

`valid_input`은 C_activity와 S_activity가 모두 유한하고 비음수인 스팟이다. B의 signed 입력 유효성은 별도다.

| 지표 | 실제 점수 배열 / 지원 마스크 | 지원 비율 분모 |
|---|---|---|
| B | `balance_B`; `balance_finite_input & finite(balance_B)` | 전체 슬라이드 스팟 수 |
| A | `activity_A`; `valid_input & finite(activity_A)` | 전체 슬라이드 스팟 수 |
| CA_strength | `ca_strength`; `valid_input & finite(ca_strength)` | 전체 슬라이드 스팟 수 |
| D | `direction_D`; `valid_input & direction_defined & finite(direction_D)` | valid_input 스팟 수 + 기존 upstream 전체 스팟 대비 유효성 게이트 |
| CA_fraction | `ca_fraction`; `valid_input & ca_defined & finite(ca_fraction)` | valid_input 스팟 수 + 기존 upstream 게이트 |

A와 CA_strength는 현재 많은 정상 입력에서 마스크가 같지만 서로 다른 배열의 finite 여부를 검사한다. 파생 CA_strength만 nonfinite인 테스트에서는 A 지원 수 100, CA_strength 지원 수 99로 구분된다. A=0인 스팟도 A/CA_strength에는 수학적으로 유효하며, D/CA_fraction의 A>epsilon 조건을 잘못 적용하지 않는다.

`support_n`은 각 마스크의 True 수, `support_fraction`은 위 분모에 대한 비율이다. 계산 정의상 유효해야 하는 곳에서 파생값이 nonfinite이면 보수적으로 FAIL한다. D/CA_fraction은 별도 defined mask를 계속 사용한다.

기술 통계는 기존 `build_pair_summary → _median` 경로에서 유한값의 median 및 Post−Pre median 차이를 계산한다. 원래의 기술 통계 계산을 바꾸지 않았다. 추론에 한해서 각 지표의 마스크로 선택한 배열을 기존 bootstrap/permutation helper에 전달하며, 통과하지 않으면 helper를 호출하지 않는다.

## 6–8. 최종 추론 조건과 결측 처리

기본값은 다음과 같으며 `ReliabilityConfig`로 설정된 기존 임계값을 따른다.

| 상태 | 조건 | 추론 |
|---|---|---|
| PASS | 지원 수 ≥30 AND 지원 비율 ≥0.80 | Pre와 Post 모두 PASS일 때만 기존 추론 실행 가능 |
| CAUTION | 지원 수 ≥30 AND 0.50≤비율<0.80 | 기술 통계만 |
| FAIL | 지원 수 <30 OR 비율<0.50; 정의된 입력의 nonfinite 파생값도 FAIL | 기술 통계만, 수학적으로 정의될 때만 표시 |

D/CA_fraction의 기존 더 엄격한 defined 및 upstream gate를 약화하지 않았다. pair 유효성과 지표별 추론 유효성은 별개다. B도 signed-source 자체의 지원 게이트를 따르고 Activity 실패에 종속시키지 않는다.

Ineligible이면 CI 양끝, raw p, BH-FDR 모두 `NaN`(JSON null). 1.0으로 대체하지 않는다. 정상적으로 계산된 p=1은 결측 대체가 아니라 실제 결과일 수 있다. 지원 부족 이유와 `spatial_null_not_calibrated`는 구분한다.

## 9. 모든 Reliability BH 경로

`bh_adjust(pvalues, eligible)`는 `finite(p) & eligible`인 위치만 BH에 넣고 나머지를 NaN으로 복원한다. eligibility의 shape가 다르면 오류다.

1. Source-correct pair family B/A/D/CA_strength/CA_fraction: 지표별 양쪽 slide PASS mask를 명시 전달.
2. 기존 Balance 호환 family: 기존 source/seed를 유지하되 각 companion 자체의 support PASS를 먼저 검사. 지원 미달 p를 생성하거나 BH에 넣지 않는다. 이 경로의 companion은 기존 signed-source 호환 계산일 뿐 새 Activity 결과로 사용하지 않는다.
3. 기존 paired-axis dependence: 양쪽 지표별 source support와 공통 support count/fraction을 모두 검사하고 eligible mask를 BH에 전달한다. 기존 Direction 검사도 추가로 유지한다.

기존 source-correct B FDR의 v2/v3 alias 필드명은 유지하지만 scope 설명을 P0 all-metric gate로 갱신했다. 호환 family 구성원이 제외되면 eligible B의 조정 q도 변할 수 있으므로 이를 숨기지 않고 아래에 기록했다.

## 10. Direction/CA_fraction 변경 여부

pair-level `_metric_sample_qc`와 `_direction_inference_support`의 구현 및 두 정의 마스크는 변경하지 않았다. 기존 D/CA pair gate를 그대로 사용한다. resampling에 전달되는 배열은 해당 지표 지원 마스크로 명시 선택하며 정상 생성 배열에서는 기존 finite 배열과 같다. 추가 회귀 테스트로 0/2/29/49/50/79 defined 스팟에서 추론이 차단됨을 확인했다.

기존 paired-axis 경로에는 모든 지표에 적용되는 source/common support gate가 추가되어 약한 공통 support에서 더 보수적이다. 신규 H/V context 경로는 변경하지 않았다.

## 11–13. 덮어쓰기 원인과 식별자

Multi-Pair는 모든 pair의 Pre/Post long frame을 보존했지만, `direction_dependence_matrix`가 모든 sample의 행을 하나의 `[axis_i, axis_j]` 셀에 순차 대입하여 마지막 sample만 남겼다. 같은 단일 행렬을 기존 CSV/PNG로 저장하는 경로가 원인이다. upstream field cache나 axes inventory set이 계산 결과를 덮어쓴 것은 아니다.

수정:

- Long 행 식별자: `(pair_label, sample_id, sample_role, dependence_type, axis_i, axis_j, metric_i, metric_j)`.
- 같은 지표의 대칭 축쌍 역순까지 정규화하여 중복을 검사한다. 중복이면 오류로 중단하며 last-wins를 허용하지 않는다.
- Matrix row index: `(pair_label, sample_id, sample_role, analysis_type, axis)`; column은 상대 축이다. 각 slide 행렬을 독립적으로 유지한다.
- Long의 모든 analysis type/축쌍을 유지한다. Matrix/기존 히트맵은 명칭대로 Direction Pearson만 보여주며, 다른 type은 long에 보존한다.
- Writer는 전체 long table에서 행렬을 재구성하므로 호출자가 넘긴 오래되거나 손실된 단일 행렬을 그대로 내보내지 않는다.
- 정렬을 고정해 sample/axis 순서를 바꿔도 같은 결과·출력이 나온다. 히트맵도 sample별 패널이다.
- 기존 파일명 `axis_dependence_long.csv`, `axis_dependence_matrix.csv`, `axis_dependence_heatmap.png`는 유지한다.

Nonempty long에는 `pair_label`, `sample_role`이 추가되고 matrix CSV에는 위 복합 index 컬럼이 추가된다. 기본 workflow는 paired-pole axis가 C/S 하나뿐이므로 기존 빈 long/header 및 1축 placeholder matrix는 그대로다. 이 기본 경로에는 기존 덮어쓰기가 실제 발현하지 않았으며, 다축 합성 검증으로 재현했다. 구 API의 sample_id-only 단일 결과는 pair/role을 빈 값으로 처리하지만 서로 다른 sample_id는 보존한다. 여러 결과의 구분 정보가 없어서 동일 identity가 반복되면 명시적으로 오류 처리한다.

내부 schema는 `v0.68-p0-metric-gates-sample-matrix-v1`이다. 공개 버전은 변경하지 않았다. Reliability 행렬/추론의 별도 cache는 없으며 실행 때 다시 계산한다. upstream scoring cache는 과학적 계산이 바뀌지 않아 그대로 사용한다. 기존 아카이브 파일의 schema를 새 것으로 바꾸거나 재라벨링하지 않았다.

## 14–15. 자동 검증

전체 **276개 PASS = 기존 246개 + 신규 30개**, 실패 0/오류 0. 신규 30개는 추론·BH·분모·마스크 20개와 덮어쓰기/반복 export 10개다. 최종 전체 실행 시간 107.749초. 이 컴퓨터의 Python 3.13.9 / Windows 11 환경이다. DataFrame 행 번호가 겹쳐도 서로 다른 논리적 결과를 중복으로 오인하지 않는 회귀 테스트도 포함했다.

핵심 사례: A/strength 각각 2, 29, 30/37, 32/40, 79/100, 50/100, 49/100, 0; exact helper boundary count=30/fraction=.80; zero-activity; nonfinite CA_strength만 발생; signed B 독립성; 명시 eligibility BH; 지원 실패 시 resampling 미호출; 호환 family의 low-fraction 차단; D/CA 회귀; 기존 axis source/common support; 두 pair/PrePost/3축 60행; 반복 export; 순서 변경; 마지막 sample 보존; 중복·역순 대칭 중복 거부; axis inventory 누락 보완.

정수 스팟으로 정확히 30개이면서 80%인 조합은 불가능하다(분모 37.5). 따라서 count 경계는 30/37, fraction 경계는 32/40, threshold 함수는 30과 .80을 직접 테스트했다. 분모를 조작하지 않았다.

동일한 독립 재현을 수정 전 소스에도 실행했다. 이전 A p=.01/q=.03, CA_strength p=.53/q=.795(지원 20/100)가 수정 후 모두 결측이다. CI 4개도 미산출로 바뀌었다. 이전 2×2 행렬에는 Post의 −1만 남았지만 수정 후 4×2 sample-keyed 행렬에 Pre +1, Post −1이 모두 존재한다. 즉 신규 테스트는 단순한 출력 존재 검사에 그치지 않는다.

기존 테스트에서 출력되던 AnnData string-index 안내와 일부 숨김 Tk 창 종료 후 after callback 정리 경고는 계속 관찰됐으나 테스트 실패는 없었다. 이를 이 패치에서 해결했다고 주장하지 않는다.

## 16–19. 실제 6쌍 회귀와 의도적 변경

같은 GSE316402 H5AD 6쌍/12슬라이드를 seed 42, 기존 기본 C/S/H/V, KNN 6, smoothing none, 기존 1,000회 resampling 설정으로 **두 번** 실행했다. 두 번 모두 6/6 완료 및 Balance golden 기준 통과. H/V context에는 이 resampling을 적용하지 않았다.

- 기존 25개 CSV 중 **21개 byte-identical**. 신규 context CSV 2개를 포함하면 **27개 중 23개 byte-identical**.
- 나머지 4개: `reliability_metric_qc.csv`(+21 QC 컬럼), `reliability_score_domain_diagnostic.csv`(+21), `reliability_pair_summary.csv`(+51), 그 fixed 사본(+51). 기존 기술 통계·counts/fractions·coverage 컬럼은 정확히 일치한다.
- 기존 컬럼 중 숫자 변경은 아래의 **독립 결과 1개**, summary와 fixed 사본에 각각 있어 **출력 셀 2개**다. 추가로 각 summary의 3개 FDR scope 설명 문자열을 갱신했다.

| pair / field | 이전 | 수정 후 | 이유 |
|---|---:|---:|---|
| sample_43 / delta_B_bh_fdr | 0.0016650016650016 | 0.0009990009990009 | 지원 부족 signed 호환 companion 4개를 BH family에서 제외 |

실제 데이터의 **공개 출력 p/FDR을 finite→NaN으로 제거한 개수는 0**이다. 본래 nonnegative Activity 지원은 충분했다. 다만 내부 signed 호환 family에서 sample_43의 A(.000999000999), D(.776223776224), CA_strength(.000999000999), CA_fraction(.343656343656) **p 4개를 제외**했다. 이 내부 companion의 조정값도 더 이상 산출 대상이 아니다. 이로 인해 eligible B의 호환 q만 위와 같이 재계산됐다. B 원시 p/기술 통계 및 source-correct B v2/v3 q는 변경되지 않았다. 합성 부족-support 재현에서는 별도로 공개 p 2개와 FDR 2개, CI 끝점 4개가 미산출로 전환됨을 확인했다.

C/S/R, B/A/D/CA_strength/CA_fraction의 기술값, interface/diffuse, FRAME2.6, H/V, comparability, coverage, 기존 D/CA support는 변하지 않았다. D/CA pair QC는 각각 PASS 2 / CAUTION 2 / FAIL 2, eligibility 2/6 유지.

Context: **84행**, **74 support-eligible / 10 Direction support-insufficient**, 계산 오류 **0**, 모든 p/FDR 결측 유지. Context long/matrix CSV는 baseline과 byte-identical이며 기술 Pearson/Spearman 값과 support 비율도 그대로다. 300 matrix cells도 유지된다. 지원 PASS는 통계·임상 유효성을 뜻하지 않는다.

## 20. 반복 실행과 SHA-256

동일 설정·seed로 두 번 생성된 **45개 artifact 중 44개가 SHA-256 byte-identical**이다. `run_metadata.json`만 `created_utc`가 다르며, **그 한 필드만** 제외하면 전체 JSON이 정확히 일치한다. 다른 경로·상태·QC 필드는 제외하지 않았다.

대표 양쪽 공통 SHA-256:

- `context_dependence_long.csv`: `1ddf54c451d42689cf6d75bcbc97c8c3254feb06e55aa81fe64c3580acbdc70c`
- `reliability_pair_summary.csv`: `73e6ef2089aa83a3c223d5f7adc12805d101b531d0dfa15b4fa8338ac06692c6`
- `reliability_metric_qc.csv`: `ce5fdb9d9c1ecfb45fa09121a6244156d925911b586af472f9a85da759d7e0a9`

전체 artifact hash와 변경 셀/추가 컬럼 목록은 작업 폴더의 `outputs/P0_VERIFICATION_20260910.json`에 기록했다. 원본 H5AD는 읽기만 했고 결과는 작업 폴더에 저장했다. 깨끗한 다른 컴퓨터에서 신규 설치 테스트를 한 것은 아니다.

## 21. 남은 P1 — 검토만, 구현하지 않음

| 우선순위 | 위치 | 위험 | 다음 수정 제안 / 회귀 영향 |
|---|---|---|---|
| 1. 입력 스케일 계약 | `workflow.py:_is_count_like`(201), `score_adata` | 전체 X의 max>20 등에 의존해 미선택 유전자 변화로도 변환이 바뀔 수 있음 | X/layer 및 count/log/processed를 명시하고 변환 이력 저장. C/S/A/H/V 전반 값·기존 baseline에 높은 영향; 호환 모드 필요 |
| 2. scorer/audit 매칭 | `workflow.py:_gene_indices`(225), `reliability/audit.py:_base_canonical`(32), `canonicalize_gene` | scorer는 대문자 매칭, 감사는 trim/version/alias까지 적용하여 사용 유전자·coverage 불일치 가능 | 실제 선택 index를 반환하는 공통 resolver. 점수·coverage·blocking·alias/Ensembl 데이터에 중~높은 영향 |
| 3. 공간 null | `reliability/exports.py:_bootstrap_delta_ci`, `_label_permutation_p`; `dependence.py:_permutation_p` | 기존 iid spot resampling은 공간 상관을 보정하지 않음. 지원 게이트 수정이 공간적 추론 타당성을 만들지는 않음 | 공간구조에 맞는 null 설계 및 calibration 별도 연구/구현. 기술값은 보존, p/CI/FDR에 높은 영향. 신규 context p는 계속 미산출 |
| 4. GUI 사전 dedup | `gene_program_validation.py:_normalize_with_duplicates`(18), `normalize_gene_list`(35), `app.py:_genes`(710), `multi_pair_ui.py:_analysis_config` | strict audit에 전달되기 전에 동일 입력 중복이 사라질 수 있음 | 원문 entries와 정규화 결과를 함께 전달, strict 감사는 원문 기반. 주로 차단/사용 흐름에 영향, 정상 unique 입력의 점수 영향 낮음 |
| 5. 분류 경계 | `reliability/models.py:validate`(79–86), `core.py:compute_axis_reliability`(104–116) | threshold=0에서 양측 조건이 겹쳐 후대입 상태가 이길 수 있음; epsilon 때문에 threshold=1은 극값 도달이 어려움 | 명시적인 경계·상호배타 정책 확정 후 테스트. opt-in 분류 라벨/비율에 영향, continuous 점수 영향 낮음 |

Strict cross-exclusivity의 중복·교집합·case/whitespace/Ensembl/alias 규칙, strict 기본 True, blocked audit CSV 출력은 변경하지 않았다. GUI의 기존 원문 보존 문제도 이 작업에서 우회 구현하지 않았다. 새 biological model, orthogonalization, normalization, spatial null, 임상 점수 또는 UI 탭을 추가하지 않았다.

## 실행과 패키지

모든 위 검증 후 별도 P0 ZIP을 만든다. 압축은 새 폴더에 풀고 `run_desktop.bat`를 실행한다. `install_desktop.bat` 및 기존 아이콘을 유지하며 standalone EXE는 아니다. 이전 `SpatialTX_Studio_Desktop_v0_68_dev_20260909.zip`의 SHA-256 `0a83a854bd292ee2e035f7f9efcd6e01ae1668deb8deb3f4377d629dadbc9234`는 그대로다. 신규 ZIP checksum은 ZIP 옆 별도 파일에 기록한다.
