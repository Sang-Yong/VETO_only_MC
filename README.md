# VETO only MC

RENE VETO 패널 15장을 검출기에서 떼어 바닥에 쌓은 테스트 스탠드의 우주선 뮤온 시뮬레이션이다. ratpac-two(Geant4) 위에서 돈다.

패널, 라이트가이드, 반사 포장, PMT, 재질·광학 표는 검출기 설치 MC(`cpnr/renesim` `main`의 `f580e9a`, PR #106)에서 그대로 가져왔다. 바뀐 것은 패널이 놓인 자리뿐이다. 내부 검출기, 차폐, 팔레트, 납 지붕은 없다.

형상 전후 비교와 뮤온 결과를 정리한 슬라이드(PPTX)는 [릴리스 `slides`](https://github.com/Sang-Yong/VETO_only_MC/releases/tag/slides)에 첨부되어 있다.

## 형상

위에서 보면 한글 "ㅠ" 모양이다. A 타입 9장을 쌓은 묶음이 가로획이고, B 타입 3장씩 쌓은 두 묶음이 80 cm 떨어져 세로획을 이룬다.

![평면 치수](doc/geo_after_plan_dims.png)
![높이 치수](doc/geo_after_elevation_dims.png)

좌표계는 x가 A 타입의 긴 축, y가 가로(A가 +y, B가 −y), z가 위다. **z = 0이 바닥**이고 원점은 평면 배치 중심의 바닥이다. 단위는 mm.

| 항목 | 값 |
|---|---|
| A 타입 | 신틸레이터 2500×600×30, 라이트가이드 포함 전체 4100. 9장을 눕혀 수직으로 쌓음 |
| A 단 | 패널 1이 맨 위, 패널 9가 맨 아래. 윗면 높이 1300에서 140 간격으로 180까지 |
| B 타입 | 1680×600×50, 라이트가이드 없음. A에 대해 90도 돌려 눕힘 |
| B 단 | B1 = 패널 10·11·12, B2 = 패널 13·14·15 (위→아래). 윗면 높이 1250, 720, 190 |
| 평면 배치 | A와 B 사이 800. B1·B2 중심은 A 전체 길이의 1/3, 2/3 지점(x = ∓683.3) |
| PMT | H7195 30개, 패널당 2개. A는 양쪽 팁 끝, B는 패널 윗면에 세워 아래를 봄 |
| MC PMT id | 0–29. 패널 k가 2k−2, 2k−1. 관 라벨과 SADC 채널은 `ratdb/VETO_ONLY/VETO_CHMAP.ratdb` |

치수는 전부 `test/gen_teststand.py` 위쪽의 상수다. 고친 뒤 `python3 test/gen_teststand.py --install`을 돌리면 형상 파일과 PMT 표, 채널맵, `test/teststand_layout.json`이 함께 다시 만들어진다.

### 배치에서 정해지지 않아 가정한 것

| 가정 | 이유 |
|---|---|
| 높이 130 cm, 125 cm는 맨 윗단 패널의 윗면 | 중심 기준이면 A가 15 mm, B가 25 mm 올라간다 |
| 단 간격 14 cm, 53 cm는 단 중심 사이 거리 | 빈 틈으로 읽으면 패널 9가 바닥 아래로 내려간다 |
| B의 PMT는 패널 윗면에 세움 | H7195 몸통이 215 mm인데 맨 아랫단 아랫면이 140 mm다 |
| B의 PMT 쌍에서 먼저 적힌 번호가 A 쪽 끝 | 어느 끝인지 주어지지 않았다. 라벨만 달라진다 |
| A의 PMT 라벨은 run 4302의 DAQ 값 | A의 라벨은 주어지지 않았다. 출처는 `cpnr/renesim` `rat4.4.x`의 `VETO_CHMAP.ratdb` |
| 바닥판, 받침대, 건물은 넣지 않음 | 배치에 없다 |

## 실행

`cpnr/ratpac-two`의 `RENE` 브랜치로 빌드한 ratpac-two가 필요하다(라이트가이드가 그 브랜치의 `genpoly` 입체를 쓴다). 설치 위치가 `~/work/with_claude/ratpac-two/install`이 아니면 `RATPAC_INSTALL`로 알려 준다.

```bash
cd VETO_only_MC
source env.sh

# 뮤온 93,000개 = 라이브타임 29.89 s. 12코어 Mac에서 10병렬로 약 9시간.
caffeinate -i ./test/run_teststand_mac.sh 93000 500 10 prod 20261215
```

인자는 순서대로 총 뮤온 수, 청크 크기, 병렬 수, 태그, 기준 시드다. 산출물은 `run/<태그>/`에 쌓인다. 같은 명령을 다시 실행하면 끝난 청크는 건너뛴다. 총 뮤온 수만 늘려 다시 실행하면 이어서 쌓인다(청크 크기의 배수로 줄 것).

| 파일 | 내용 |
|---|---|
| `run/<태그>/<태그>.root` | 트리 `output`. 생성한 뮤온 하나가 한 행이고, 아무것도 못 맞힌 뮤온도 행으로 남는다 |
| `run/<태그>/summary.txt` | 생성 수, 유입률, 라이브타임 |
| `run/<태그>/ntuple/nt_<i>.root` | 청크별 출력 |

주요 브랜치: 1차 뮤온의 `mcpdg`, `mcx` `mcy` `mcz`(mm), `mcu` `mcv` `mcw`, `mcke`(MeV). PMT별 진리 광전자는 `mcPMTID`와 `mcPMTNPE`(광전자를 낸 PMT만 담긴다). DAQ 에뮬레이션은 없다. `evid`, `nhits`, `triggerTime`은 쓰지 않는다.

**라이브타임 = 행 수 ÷ 3111.4 μ/s.** 3111.4는 생성 상자(중심 (0, 0, 800), 반치수 2500×1800×800) 전체로 들어오는 뮤온율이고, `guan_muon_gen.py --stats`가 찍는 값이다. Guan 모형, 0.3–1000 GeV, 차폐 없음.

## 분석

```bash
~/opt/anaconda3/bin/python test/analyze_teststand.py <출력 폴더> run/prod/prod.root --tag prod --thr 10
```

uproot, awkward, numpy, matplotlib이 필요하다. `<출력 폴더>/figures/sim_*_prod.png`와 `<출력 폴더>/tables/sim_*_prod.{csv,md}`를 만든다. 본 생산 파일(93,000행)로 7초쯤 걸린다.

- **통과**: 1차 뮤온의 직선 궤적이 신틸레이터 상자(라이트가이드 제외)를 지나는 것.
- **패널 신호**: 그 패널의 두 PMT가 모두 광전자 N개 이상. 기본 N = 10.
- **기대 통과율**: 125.27 /m²/s × 윗면 면적 + 62.25 /m²/s × (x, y에 수직인 옆면 하나씩의 면적). 두 계수는 생성기의 수평면 플럭스와, 생성 상자의 유입률에서 윗면 몫을 뺀 옆면 플럭스다. A 193.7 Hz, B 133.4 Hz.

### 본 생산 결과 (뮤온 93,000개, 29.89 s, N = 10)

| 항목 | 값 |
|---|---|
| 패널 통과율 | A 189.2–192.6 Hz (각 ±2.5), B 130.8–133.5 Hz (각 ±2.1). 기대와의 편차는 −1.8σ(패널 1)에서 +0.1σ(패널 14) |
| 패널 효율 (신호이면서 통과 ÷ 통과) | A 0.9895–0.9961, B 0.9945–0.9985 |
| 통과 뮤온의 PMT 평균 광전자 | A 128–138, B 602–631 |
| A 9단 모두 신호 | 1737건, 58.1 ± 1.4 Hz |
| B1, B2 각각 3단 모두 신호 | 1143건 38.2 ± 1.1 Hz, 1113건 37.2 ± 1.1 Hz |
| 맨 위·맨 아래 단 신호를 조건으로 한 가운데 단 효율 | A 패널 2–7은 1740/1741, 패널 8은 1738/1741. B1 패널 11은 1143/1151, B2 패널 14는 1113/1114 |

오차는 통계 오차뿐이다. 광전자는 MC 진리값이고 전자회로 문턱, 이득, 시간 창은 들어 있지 않다. 율은 바닥·건물·받침대가 없는 열린 하늘을 가정한 값이다. 패널 효율이 1보다 작은 것은 대부분 모서리를 스친 짧은 경로 때문이다(통과했는데 놓친 것의 65 %가 신틸레이터 안 경로 5 mm 미만). A의 위 두 단과 B의 맨 위 단(패널 1, 2, 10, 13)에서 경로 10 mm 이상인 통과는 18,955건 중 놓친 것이 없다. 가운데 단 효율은 조건으로 쓰는 패널의 문턱에 따라 달라진다(A에서 N = 3이면 0.989, N ≥ 7이면 0.9993 이상). 1보다 작은 몫은 모두 조건이 깨끗하지 않은 사건, 곧 조건 패널의 신호는 있지만 직선이 맨 위·맨 아래 단을 둘 다 지나지는 않은 사건에서 나온다. 둘 다 지난 사건에서는 가운데 단이 놓친 것이 0건이다(N = 10에서 A 0/11963, B1 0/1092, B2 0/1069). B1과 B2는 x = 0 면에 대해 거울 대칭이라 같은 값이 기대되고, 놓친 8건 대 1건은 확률 약 4 %의 요동이다.

### 기하 통과율은 생성기만으로 확인할 수 있다

통과 판정은 1차 뮤온의 직선 궤적이라 생성기 출력만으로 정해진다. `test/check_generator_rates.py`는 Geant4 없이 생성기를 씨앗마다 돌려 패널 통과 수를 세고 기대 통과율과 비교한다.

```bash
# 인자: 생성기, 배치 JSON, 씨앗당 뮤온 수, 첫 씨앗, 씨앗 수
~/opt/anaconda3/bin/python test/check_generator_rates.py test/guan_muon_gen.py test/teststand_layout.json 500 20261215 186      # 본 생산과 같은 씨앗
~/opt/anaconda3/bin/python test/check_generator_rates.py test/guan_muon_gen.py test/teststand_layout.json 500000 100000 400   # 독립 표본 2억 개, 7분쯤
```

- 기대 통과율의 식은 생성기 4.07억 개에서 맞는다. 패널 15장의 통과 수의 합 ÷ 기대 = 0.99999 ± 0.00011.
- 생성기만으로 구한 기하 통과율: 패널 1장 이상 899.7 ± 0.1 Hz, A 9장 모두 56.94 ± 0.03 Hz(1.6억 개), B1 3장 모두 37.24 ± 0.04 Hz, B2 3장 모두 37.21 ± 0.04 Hz(6,000만 개).
- **본 생산 표본(씨앗 20261215부터 186개)은 패널을 1장 이상 지난 뮤온이 885.7 ± 4.6 Hz로 위 값보다 1.6 % 적다(−3.0σ).** 그 표본의 통계 요동이다. 연속 씨앗 20만 개(뮤온 1억 개)를 186개씩 묶으면 묶음 사이 흩어짐이 이항 분포와 맞고, 이만큼 낮은 묶음은 1,075개 중 1개다(기대 1.4개). 위 표의 율(Hz) 가운데 패널을 적게 지나는 뮤온이 주로 기여하는 것은 1–2 % 낮게 나왔을 수 있다. 효율과 평균 광전자는 영향이 없다. 표의 율 오차는 √n ÷ 라이브타임이고, 이 절의 오차는 뮤온 수를 고정한 이항 오차다.
- 같은 씨앗으로 돌리면 `analyze_teststand.py`가 ROOT 파일에서 센 통과 수(패널 1장 이상 26,473, A 9장 모두 1,737)가 그대로 나온다.

### PMT 광전자 히스토그램 직접 그리기

PMT별 광전자 수는 트리 `output`의 `mcPMTNPE`에 있다. `mcPMTID`와 길이가 같은 벡터이고, 광전자를 1개 이상 낸 PMT만 담긴다.

```bash
source env.sh
root -l 'test/draw_pmt_npe.C("run/prod/prod.root", "pmt_npe_all.png")'          # PMT 0-29
root -l 'test/draw_pmt_npe.C("run/prod/prod.root", "pmt_npe_A.png", 0, 17)'     # Type A만
root -l 'test/draw_pmt_npe.C("run/prod/prod.root", "pmt_npe_B.png", 18, 29)'    # Type B만
```

매크로는 PMT마다 한 칸씩 그려 PNG로 저장하고, PMT별 뮤온 수와 율, 평균을 찍는다. ROOT 프롬프트(`root -l run/prod/prod.root`)에서 한 줄씩 그릴 수도 있다.

```cpp
output->Draw("mcPMTNPE>>h0(100,0,500)", "mcPMTID==0")                       // PMT 하나
output->Draw("mcPMTNPE>>h0c(100,0,500)", "mcPMTID==0 && mcPMTNPE>=10")      // 10 PE 이상만
output->Draw("mcPMTNPE:mcPMTID>>h2(30,-0.5,29.5,200,0,2000)", "", "colz")   // 30개를 한눈에
output->Draw("Sum$(mcPMTNPE*(mcPMTID==0||mcPMTID==1))>>hp(150,0,900)",
  "Sum$(mcPMTNPE*(mcPMTID==0))>=10 && Sum$(mcPMTNPE*(mcPMTID==1))>=10")     // 패널 1의 두 PMT 합
```

- `mcPMTID`는 패널 k의 두 PMT가 2k−2, 2k−1이다. 0–17이 Type A(패널 1–9), 18–29가 Type B(패널 10–12가 B1의 상·중·하단, 13–15가 B2의 상·중·하단). A는 짝수 id가 +x 끝이고, B는 짝수 id가 A 쪽(+y) 끝이다. PMT 라벨은 `test/teststand_layout.json`의 `label`에 있다.
- 0 PE는 히스토그램에 없다. 패널을 지나지 않은 뮤온이 낸 작은 신호(1~수 PE)도 들어 있어서, 평균은 위 표의 통과 뮤온 기준 값보다 낮게 나온다. PMT 0의 평균은 전체 104, 10 PE 이상 124, 통과 뮤온만 128이다.
- ROOT를 열 때 나오는 `no StreamerInfo`, `version mismatch`, `RAT: Libraries loaded.`는 이 트리를 읽는 데 영향이 없다.

## 알아 둘 것

- **`PMT_GAP`은 0.0이어야 한다.** 유리 앞면이 패널 면에 닿고, ratpac의 PMT 공기 외피가 패널 안으로 0.1 mm 겹친다. 빛은 그 겹침 덕분에 PMT로 들어간다. `cpnr/renesim` #122처럼 0.1 mm를 띄우면 광자가 패널에서 world로 나가면서 반사 포장 경계에 막혀, 이 ratpac 빌드에서는 PMT 30개의 광전자가 전부 0이 된다.
- **뮤온 생성기는 원본과 다르다.** 원본은 방향을 `flux × cosθ`에서 뽑는데, 이는 상자 윗면만 지나는 분포다. 옆면으로 들어오는 기울어진 뮤온이 빠져 방향이 수직에 몰린다. 여기서는 상자가 그 방향에 내보이는 면적으로 가중해 뽑는다. 유입률과 명령행 인자는 같다. 원본으로 만든 샘플은 스탠드 상자에서 패널 통과율이 2–5 %, 맨 위·맨 아래 단을 함께 지나는 비율이 11–15 % 높게 나온다.
- **겹침 검사**(`/geometry/test/run`, 허용 오차 0.01 mm)는 겹침 0건을 보고한다. 다만 PMT 입체(`GLG4TorusStack`)에 `GetPointOnSurface`가 없어 PMT 표면은 검사되지 않는다. 위의 0.1 mm 겹침은 이 검사에 잡히지 않는다.
- 계산 시간은 광학 광자 추적이 지배한다. 패널을 지난 뮤온 하나에 CPU 약 11초, 생성 뮤온 하나에 평균 3.3초다(본 생산 실측). 라이브타임 60 s는 10병렬로 17시간쯤 걸린다.
- 실행 로그에 `OpBoun05` 경고(`G4OpBoundaryProcess`의 반복 한계 초과)가 뮤온 500개에 5번꼴로 찍힌다. 본 생산 전체에서 899번이고 검출된 광전자 수의 2×10⁻⁵이라 무시할 수 있는 크기다.

## 파일

| 경로 | 내용 |
|---|---|
| `ratdb/VETO_ONLY/` | experiment `VETO_ONLY`의 표. `ELEMENTS`, `MATERIALS`, `OPTICS`, `PMT`, `VETO_MATERIALS`, `VETO_OPTICS`, `VETO_SHAPE`는 renesim 원본 그대로. `veto_teststand.geo`, `PMTINFO_VETO`, `VETO_CHMAP`은 생성기가 만든다 |
| `test/gen_teststand.py` | 형상 생성기 |
| `test/teststand_layout.json` | 패널 중심·반치수, PMT 위치·방향·라벨, 생성 상자. 분석과 그림이 읽는다 |
| `test/guan_muon_gen.py` | 해수면 뮤온 생성기. `--center` 추가, 각분포 수정 |
| `test/run_teststand_mac.sh` | 생성, 병렬 실행, 병합, 라이브타임 기록 |
| `mac/cosmic_teststand.mac.in` | 실행 매크로 틀 |
| `test/analyze_teststand.py` | 뮤온 분석. 패널 통과율, PMT 광전자, 문턱 훑기, 동시 계수, 가운데 단 효율의 그림과 표 |
| `test/draw_pmt_npe.C` | PMT별 광전자 수 히스토그램을 그리는 ROOT 매크로 |
| `test/check_generator_rates.py` | Geant4 없이 생성기만 돌려 패널의 기하 통과율을 세고 기대값과 비교한다 |
| `test/draw_geometry_compare.py` | 검출기 설치 배치와 스탠드 배치를 나란히 그리고 패널·PMT 대응표를 만든다. matplotlib과, 설치 배치를 읽을 renesim 체크아웃(`--before`, `f580e9a`)이 필요하다 |
| `env.sh` | ratpac 환경과 `VETO_ONLY` 표를 찾게 하는 RATSHARE 오버레이 |
