// PMT별 광전자 수(mcPMTNPE) 히스토그램을 한 장에 그린다.
//
//   root -l 'test/draw_pmt_npe.C("run/prod/prod.root", "pmt_npe_all.png")'          // PMT 0-29
//   root -l 'test/draw_pmt_npe.C("run/prod/prod.root", "pmt_npe_A.png", 0, 17)'     // Type A만
//   root -l 'test/draw_pmt_npe.C("run/prod/prod.root", "pmt_npe_B.png", 18, 29)'    // Type B만
//
// 트리 output은 생성 뮤온 하나가 한 행이다. mcPMTID와 mcPMTNPE는 길이가 같은 벡터이고
// 광전자를 1개 이상 낸 PMT만 담긴다(0 PE는 없다). 패널 k의 두 PMT가 id 2k-2, 2k-1이다:
// 0-17은 Type A(패널 1-9), 18-29는 Type B(패널 10-15). 라벨은 test/teststand_layout.json.
// 패널을 지나지 않은 뮤온이 낸 작은 신호도 들어 있으므로 평균은 "패널을 지난 뮤온" 기준
// (test/analyze_teststand.py)보다 낮게 나온다. 광전자 수는 MC 진리값이다.
void draw_pmt_npe(const char *fname = "run/prod/prod.root", const char *out = "pmt_npe_all.png",
                  int first = 0, int last = 29) {
  TFile *f = TFile::Open(fname);
  TTree *t = (TTree*)f->Get("output");
  double live = t->GetEntries() / 3111.4;   // 라이브타임 (s) = 행 수 / 생성 상자 유입률
  printf("%s: %lld muons, live time %.2f s\n", fname, t->GetEntries(), live);

  gStyle->SetOptStat(1110);                 // entries, mean, std dev
  gStyle->SetTitleFontSize(0.062);
  gStyle->SetStatW(0.27);
  gStyle->SetStatH(0.20);
  const int ncol = 6, nrow = (last - first + ncol) / ncol;
  TCanvas *c = new TCanvas("c", "PMT NPE", 300 * ncol, 300 * nrow);
  c->Divide(ncol, nrow);
  for (int id = first; id <= last; id++) {
    c->cd(id - first + 1);
    gPad->SetLogy();
    gPad->SetLeftMargin(0.17);
    gPad->SetBottomMargin(0.14);
    double xmax = id < 18 ? 600 : 3000;     // Type A / Type B
    TH1D *h = new TH1D(Form("h%d", id), Form("PMT %d (panel %d);NPE;muons / bin", id, id / 2 + 1), 100, 0, xmax);
    h->GetXaxis()->SetLabelSize(0.055);
    h->GetYaxis()->SetLabelSize(0.055);
    h->GetXaxis()->SetTitleSize(0.06);
    h->GetYaxis()->SetTitleSize(0.06);
    h->GetYaxis()->SetTitleOffset(1.35);
    t->Draw(Form("mcPMTNPE>>h%d", id), Form("mcPMTID==%d", id));
    printf("PMT %2d  panel %2d  muons %6.0f  rate %6.1f Hz  mean NPE %7.1f\n",
           id, id / 2 + 1, h->GetEntries(), h->GetEntries() / live, h->GetMean());
  }
  c->SaveAs(out);
}
