# SpatialTX v0.69 준비 1차 테스트 빌드 — 2026-09-28

정식 v0.69 배포판이 아닙니다. 프로그램 내부 버전은 아직 0.68-dev로 표시됩니다.
이번 ZIP은 QUBO 후보 상태 관리와 입력/유전자 감사 기반 개선을 포함합니다.
기존 배포판 폴더를 덮어쓰지 말고 새 폴더에서 실행하십시오.

## 설치와 실행

1. ZIP 전체를 새 폴더에 압축 해제합니다. 압축 파일 안에서 바로 실행하지 마십시오.
2. Python 3.11 이상이 필요합니다. 기존 Anaconda 환경도 사용할 수 있습니다.
3. 처음 설치하거나 의존성 오류가 있으면 install_desktop.bat를 실행합니다.
   이 파일은 선택한 Python 환경에 패키지를 설치하며 인터넷이 필요합니다.
   이미 같은 컴퓨터에서 이전 버전을 실행했다면 run_desktop.bat를 먼저 실행해도 됩니다.
4. run_desktop.bat로 실행합니다. 독립 실행 EXE는 아닙니다.
5. 결과는 이전 결과와 구분되는 새 출력 폴더에 저장하십시오.

## 확인할 항목

### QUBO

- 한쪽만 최적화/적용하고 반대쪽은 고정해도 동작해야 합니다.
- C/S 후보를 각각 계산한 뒤 한쪽을 적용하면, 반대쪽 입력이 바뀐 기존 후보는
  Apply가 비활성화되고 재최적화 안내가 나와야 합니다.
- 양쪽을 바꾸려면 C 최적화 → C 적용 → S 최적화 → S 적용 순서로 진행합니다.
  반대 순서도 가능합니다. 최종 적용 후 지도를 다시 계산하십시오.

### Main Mapper 설정 불러오기

- Scoring and output → Optional robustness and memory diagnostics에서
  `Load Main Mapper parameter log...` 버튼을 확인하십시오.
- Export parameter log를 켜고 이 테스트 빌드로 Main Mapper 분석을 실행합니다.
- 생성된 parameter_log.json을 불러오면 C/S 목록, 임계값, 정규화·스무딩 등
  Main Mapper 설정이 복원됩니다. 입력/출력 경로와 QUBO seed/H/V 설정은 복원하지 않습니다.
- 기존 0.68 로그는 새 schema가 없어 거부됩니다. 이번 빌드에서 새로 생성한 로그를 사용하십시오.
- 설정을 불러오는 것만으로 분석이 자동 실행되지는 않습니다.

### 유전자 감사

- Multi-Pair에서 Reliability Layer를 켜고 실행한 뒤 reliability_gene_coverage.csv를 확인합니다.
- scorer_selected_indices는 실제 매칭 규칙의 feature index(0부터 시작),
  scorer_missing_genes는 누락, scorer_ambiguous_genes는 다중 매칭입니다.
- matching_consistency가 MISMATCH이면 기존 계산 규칙과 canonical 감사 규칙이
  다른 feature를 인식하는 경우입니다. 이번 빌드는 이를 표시하며 자동으로 점수를 바꾸지 않습니다.

## 아직 포함되지 않은 기능

X/layer 선택, raw/log/processed 수동 지정, canonical 매칭의 실제 점수 적용,
전체 세션/seed 저장은 후속 작업입니다. 입력은 여전히 AnnData.X이며 기존
자동 스케일 판별을 사용합니다. 공간 보정 통계나 임상적 해석을 추가하지 않았습니다.

연구용이며 임상 의사결정에 사용하지 마십시오.
