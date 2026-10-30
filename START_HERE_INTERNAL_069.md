# SpatialTX 0.69 내부 메뉴 테스트판

2026-10-13. 외부 공개용 릴리즈가 아닙니다.

새 폴더에 압축을 모두 풀고 run_desktop.bat을 실행하십시오.
의존성 설치가 필요하면 install_desktop.bat을 먼저 실행하십시오. 선택된 Python 환경에 패키지가 설치되며 인터넷이 필요합니다.

## 변경 메뉴

Main Mapper → Scoring and output → Advanced input settings (Main Mapper).

- 기본적으로 접혀 있습니다. 체크하면 matrix/layer/scale 옵션을 펼칩니다.
- 기본값은 X + legacy_auto로 동일합니다.
- 설정을 변경하면 접혀 있어도 Custom input active와 실제 입력 설정이 표시됩니다.
- 접는 동작은 설정을 초기화하지 않습니다. 기본값으로 돌아가려면 X와 legacy_auto를 선택하십시오.
- 설정 로그 복원 시 표시도 갱신됩니다.

계산 엔진과 지표 정의는 이번 메뉴 수정에서 변경하지 않았습니다. 계산 버전 표시는 기존 0.68-dev를 유지하고 메뉴에 0.69 internal menu preview를 표시합니다.

명시적 입력 설정은 Main Mapper에만 연결되어 있습니다. 비교 분석, QUBO GUI, Advanced Analysis는 X + legacy_auto 이외 설정에서 실행을 차단합니다. 독립 Advanced / Experimental 도구는 이 옵션을 공유하지 않습니다.

결과 화면 단순화, 전체 분석 입력 연결, 새 6쌍 회귀 검증은 이번 메뉴 변경에 포함되지 않습니다. 과거 SELECTOR_TEST 안내서는 이전 체크포인트 기록이며 이 안내서를 우선하십시오.

GitHub 업로드와 기존 ZIP 덮어쓰기는 하지 않았습니다. 연구용이며 임상 판단용이 아닙니다.
