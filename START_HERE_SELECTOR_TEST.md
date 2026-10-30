# SpatialTX v0.69 준비 — 입력 선택기 테스트판 (2026-10-13)

정식 v0.69 배포판이 아닙니다. 화면의 기존 버전 표시는 0.68-dev입니다.

## 실행

1. ZIP을 새 폴더에 전부 압축 해제하십시오. 기존 프로그램에 덮어쓰지 마십시오.
2. 기존 Python/의존성이 설치되어 있으면 `run_desktop.bat`을 실행하십시오.
3. 의존성이 없으면 `install_desktop.bat`을 먼저 실행하십시오. 인터넷 연결이 필요하며 선택된 Python 환경에 패키지를 설치합니다. 독립 EXE는 아닙니다.

## 새 선택기

Main Mapper → 3 Scoring and output → Input matrix and scale (Main Mapper).

- Source: X 또는 layer.
- layer 사용 시 샘플들을 선택하고 Find shared layers를 누르십시오. 선택된 파일에 공통으로 존재하는 layer 이름이 드롭다운에 표시됩니다. 정확한 이름을 직접 입력할 수도 있습니다.
- layer가 없거나 이름이 잘못되면 실패로 보고하며 X로 대체하지 않습니다.
- legacy_auto: 기존 자동 휴리스틱을 보존합니다. 실제 스케일을 검증한다는 의미는 아닙니다.
- raw_counts: 음수가 없는 정수형 count를 검사하고 log1p를 한 번 적용합니다. 라이브러리 크기 정규화는 추가하지 않습니다.
- log1p: 이미 변환한 데이터로 선언합니다. 추가 로그 변환을 하지 않습니다.
- processed: 전처리된 값을 그대로 사용합니다. 음수도 허용하나 Activity 유효성이 자동으로 확보되지는 않습니다.

기본 X + legacy_auto로 먼저 기존 결과와 비교하십시오. 실제 데이터 생성 과정을 모르는 상태에서 스케일을 추측하지 마십시오.
입력 설정은 결과의 run_config/parameter_log에 저장되며 새 로그를 불러오면 복원됩니다.

## 현재 지원 범위

선택기는 Main Mapper에 적용됩니다. 비교 분석(H/V 포함), QUBO GUI, Advanced Analysis에는 아직 명시적 입력 설정을 연결하지 않았습니다. 이 기능들은 X + legacy_auto가 아니면 실행을 차단합니다. Advanced / Experimental의 별도 도구는 이 선택기를 공유하지 않습니다.
QUBO 계산 API의 입력 옵션 지원과 GUI 연결은 별개입니다. 전체 분석 경로 연결은 후속 작업입니다.

연구용이며 임상 판단에 사용할 수 없습니다. GitHub에는 자동 업로드하지 않았습니다.
