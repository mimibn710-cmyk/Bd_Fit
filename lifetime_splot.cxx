#ifndef __CINT__
#include "RooGlobalFunc.h"
#endif
#include "lifetime_splot.h"
#include "RooDataSet.h"
using namespace std;
using namespace RooFit;
using namespace RooStats;


lifetime_splot::lifetime_splot(RooRealVar *mass,RooRealVar *time, RooRealVar *timeErr, RooRealVar *pt, RooDataSet *inputData, RooAbsPdf *massSigPDF,RooAbsPdf *massBckPDF_prompt,RooAbsPdf *massBckPDF_combinatorial, RooAbsPdf *massJpsiXPDF=NULL) {
    cout << "running constructor" << endl;
    m_massSigPDF   = massSigPDF;
    m_massBckPDF_prompt   = massBckPDF_prompt;
    m_massBckPDF_combinatorial   = massBckPDF_combinatorial;
    if (massJpsiXPDF!=NULL) m_massJpsiXPDF = massJpsiXPDF;

    m_mass    = new RooRealVar(*mass);
    m_time    = time;
    m_timeErr = timeErr;
    m_pt      = pt;
    m_timeErr->setBins(70) ;
    m_pt->setBins(50) ;

    //m_data = inputData;
    m_data = (RooDataSet*) inputData->reduce(RooArgSet(*m_mass,*time, *m_timeErr,*m_pt));

    m_signalYield = new RooRealVar ("m_signalYield", "signalYield",3.93617e+06,                    0, m_data->numEntries());
    m_JpsiXYield  = new RooRealVar ("m_JpsiXYield" , "JpsiXYield" ,7.19527e+05,                    0, m_data->numEntries());
    m_bkgYield_prompt    = new RooRealVar ("m_bkgYield_prompt"   , "bkgYield"   ,0.6*m_data->numEntries(), 0, m_data->numEntries());
    m_bkgYield_combinatorial    = new RooRealVar ("m_bkgYield_combinatorial"   , "bkgYield"   ,0.6*m_data->numEntries(), 0, m_data->numEntries());
    m_bkgYield    = new RooRealVar ("m_bkgYield"   , "bkgYield"   ,0.6*m_data->numEntries(), 0, m_data->numEntries());

}

lifetime_splot::~lifetime_splot(){
    //delete m_data;
}

void lifetime_splot::BuildTotalPDF(bool useJpsiXgenericPDF=true){
    cout << "running BuildTotalPdf" << endl;

    JpsiX_scale  = new RooRealVar    ("JpsiX_scale", "Scale of Tanh",-2.68675e-02,-0.2,-0.01);
    JpsiX_offset = new RooRealVar    ("JpsiX_offset", "Offset of Tanh", 5.12876e+03,5121.70-25,5121.70+25);

    RooGenericPdf *JpsiXmassGenericPDF = new RooGenericPdf("JpsiXmassGenericPDF","JpsiXmassGenericPDF","1+TMath::TanH(@2*(@0-@1))",RooArgList(*m_mass,*JpsiX_offset,*JpsiX_scale));
    if (m_massJpsiXPDF==NULL)cout << "massJpsiXPDF is NULL" << endl;

    if (useJpsiXgenericPDF and !m_massJpsiXPDF) {
        m_massJpsiXPDF = JpsiXmassGenericPDF;
    }
    m_massSigPDF->Print();
    m_massBckPDF_prompt->Print();
    m_massBckPDF_combinatorial->Print();
    m_promptFraction = new RooRealVar    ("m_promptFraction", "promptFraction",0.6,0.0,1.0); 
    m_massBckPDF = new RooAddPdf  ("m_massBckPDF", "m_massBckPDF", RooArgList(*m_massBckPDF_prompt, *m_massBckPDF_combinatorial), *m_promptFraction);
    if(m_massJpsiXPDF)m_massJpsiXPDF->Print();
    if (m_massJpsiXPDF!=NULL) m_totalPDF = new RooAddPdf  ("masstotalPDF", "masstotalPDF", RooArgList(*m_massSigPDF, *m_massBckPDF,*m_massJpsiXPDF), RooArgSet(*m_signalYield,*m_bkgYield,*m_JpsiXYield));
    else                      m_totalPDF = new RooAddPdf  ("masstotalPDF", "masstotalPDF", RooArgList(*m_massSigPDF, *m_massBckPDF                ), RooArgSet(*m_signalYield,*m_bkgYield              ));

    return;
}

void lifetime_splot::RunSplot(){
     cout << "running RunSplot" << endl;
     RooDataHist* mass_dataHist = new RooDataHist("mass_dataHist", " mass_dataHist", *m_mass,*m_data);     
     m_totalPDF->fitTo(*mass_dataHist,Extended(),RooFit::InitialHesse(kTRUE),NumCPU(8),Timer(kTRUE));
     m_data->convertToVectorStore();
     RooFitResult *resultSimpleMass = m_totalPDF->fitTo(*m_data,Extended(),NumCPU(8),Timer(kTRUE),Save());

     RooArgList fitargs = resultSimpleMass->floatParsFinal(); 
     //TIterator* iter = fitargs.createIterator();
     //for (RooAbsArg *a = (RooAbsArg *) iter->Next(); a != 0; a = (RooAbsArg *) iter->Next()) {
     for(auto a : fitargs){
         RooRealVar *rrv = dynamic_cast<RooRealVar*>(a);
         if(rrv) {
             TString var_name = rrv->GetName();
             if (var_name == "m_signalYield" or var_name == "m_JpsiXYield" or var_name == "m_bkgYield_prompt" or var_name == "m_bkgYield_combinatorial" or var_name == "m_bkgYield") continue;
             rrv->setConstant(true);rrv->Print();
         }
     } 
     cout << "running Splot itself" << endl;

     m_signalYield->setConstant(false);
     m_bkgYield_prompt->setConstant(false);
     m_bkgYield->setConstant(false);
     m_bkgYield_combinatorial->setConstant(false);
     m_JpsiXYield->setConstant(false);

     RooMsgService::instance().setSilentMode(true);
     RooStats::SPlot* sData=NULL;
     if (m_massJpsiXPDF) sData = new RooStats::SPlot("sData","An SPlot",*m_data, m_totalPDF,RooArgList(*m_signalYield,*m_bkgYield,*m_JpsiXYield) );
     else                sData = new RooStats::SPlot("sData","An SPlot",*m_data, m_totalPDF,RooArgList(*m_signalYield,*m_bkgYield              ) );

//     RooMsgService::instance().setSilentMode(false);

    std::cout << "Check SWeights:"    << std::endl << std::endl;
    std::cout <<  "Yield of Sig is "  << m_signalYield->getVal() << ".  From sWeights it is " << sData->GetYieldFromSWeight("m_signalYield") << std::endl;
    std::cout << "Yield of Bkg is "   << m_bkgYield   ->getVal() << ".  From sWeights it is " << sData->GetYieldFromSWeight("m_bkgYield")    << std::endl << std::endl;
    std::cout << "Yield of JpsiX is " << m_JpsiXYield ->getVal() << ".  From sWeights it is " << sData->GetYieldFromSWeight("m_JpsiXYield")  << std::endl << std::endl;

    static const TString sSig  ("_sig"  );
    static const TString sBkg_prompt  ("_bkg_prompt"  );
    static const TString sBkg_combinatorial  ("_bkg_combinatorial"  );
    static const TString sBkg  ("_bkg"  );
    static const TString sJpsiX("_jpsiX");

    RooDataSet* m_dataw_sig=NULL;
    RooDataSet* m_dataw_bck_prompt=NULL;
    RooDataSet* m_dataw_bck_combinatorial=NULL;
    RooDataSet* m_dataw_bck=NULL;
    RooDataSet* m_dataw_jpx=NULL;
    
    //m_dataw_sig   = new RooDataSet(m_data->GetName()+sSig  ,m_data->GetTitle()+sSig  ,m_data,*m_data->get(),0,"m_signalYield_sw") ;
    //m_dataw_bck   = new RooDataSet(m_data->GetName()+sBkg  ,m_data->GetTitle()+sBkg  ,m_data,*m_data->get(),0,"m_bkgYield_sw") ;
    //m_dataw_bck_prompt   = new RooDataSet(m_data->GetName()+sBkg_prompt  ,m_data->GetTitle()+sBkg_prompt  ,m_data,*m_data->get(),0,"m_bkgYield_prompt_sw") ;
    //m_dataw_bck_combinatorial   = new RooDataSet(m_data->GetName()+sBkg_combinatorial  ,m_data->GetTitle()+sBkg_combinatorial  ,m_data,*m_data->get(),0,"m_bkgYield_combinatorial_sw") ;
    //if (m_massJpsiXPDF!=NULL) m_dataw_jpx = new RooDataSet(m_data->GetName()+sJpsiX,m_data->GetTitle()+sJpsiX,m_data,*m_data->get(),0,"m_JpsiXYield_sw") ;
    m_dataw_sig = new RooDataSet(
      m_data->GetName()+sSig,
      m_data->GetTitle()+sSig,
      *m_data->get(),
      RooFit::Import(*m_data),
      RooFit::WeightVar("m_signalYield_sw")
      );
    m_dataw_bck = new RooDataSet(
      m_data->GetName()+sBkg,
      m_data->GetTitle()+sBkg,
      *m_data->get(),
      RooFit::Import(*m_data),
      RooFit::WeightVar("m_bkgYield_sw")
      );
      if (m_massJpsiXPDF!=NULL)
      m_dataw_jpx = new RooDataSet(
      m_data->GetName()+sJpsiX,
      m_data->GetTitle()+sJpsiX,
      *m_data->get(),
      RooFit::Import(*m_data),
      RooFit::WeightVar("m_JpsiXYield_sw")
      );

    TString name_hist_obs_selection = "B_tau_MinA0_err:B_pT";
    
    m_dataw_bck_prompt = m_dataw_bck;
    m_dataw_bck_combinatorial = m_dataw_bck;

    TH_signalPunzi     = m_dataw_sig->createHistogram(*m_timeErr,*m_pt);
    TH_backgroundPunzi_prompt = m_dataw_bck_prompt->createHistogram(*m_timeErr,*m_pt);
    TH_backgroundPunzi_combinatorial = m_dataw_bck_combinatorial->createHistogram(*m_timeErr,*m_pt);
    if (m_massJpsiXPDF!=NULL)  TH_JpsiXPunzi = m_dataw_jpx->createHistogram(*m_timeErr,*m_pt);

    if (m_massJpsiXPDF!=NULL){
        for (int bin_i=1;bin_i< TH_JpsiXPunzi->GetNbinsX()+1;bin_i++){
            for (int bin_j=1;bin_j<TH_JpsiXPunzi->GetNbinsY()+1;bin_j++){
                double tested_bin_value = TH_JpsiXPunzi->GetBinContent(bin_i,bin_j);
                if (tested_bin_value<=0) TH_JpsiXPunzi->SetBinContent(bin_i,bin_j,1.e-5);
            }
        }
    }
    //Gaussian smearing Part
    Double_t maxStat = 10000;
    std::vector<TH2F*>    h = { TH_signalPunzi, TH_backgroundPunzi_prompt, TH_backgroundPunzi_combinatorial};
    std::vector<TH2F*>    k = { NULL , NULL , NULL  };
    std::vector<TH2F*>    d = { NULL , NULL , NULL  };
    std::vector<TH2F*>    p = { NULL , NULL , NULL  };
    std::vector<TH1F*>   d1 = { NULL , NULL , NULL  };
    std::vector<TH1F*>   p1 = { NULL , NULL , NULL  };
    std::vector<TGraph*> w1 = { NULL , NULL , NULL  };
    std::vector<TGraph*> w2 = { NULL , NULL , NULL  };
  for ( UInt_t i=0; i < h.size(); i++ ) {
h[i]->Draw("colz");
    k[i] = new TH2F(*h[i]); k[i]->Reset(); k[i]->SetName(TString::Format("%s_smoothed", h[i]->GetName()));
    d[i] = new TH2F(*h[i]); d[i]->Reset(); d[i]->SetName(TString::Format("%s_diffs"   , h[i]->GetName()));
    p[i] = new TH2F(*h[i]); p[i]->Reset(); p[i]->SetName(TString::Format("%s_pulls"   , h[i]->GetName()));
    h[i]->SetYTitle("Original Punzi Histogram");
    k[i]->SetYTitle("Smoothed Punzi Histogram");
    d[i]->SetYTitle("Difference");
    p[i]->SetYTitle("Pulls");
    w1[i] = new TGraph();
    w2[i] = new TGraph();
    d1[i] = new TH1F(TString::Format("%s_diffs_1d", h[i]->GetName()), "1D Diffs", 1000, -100, 100);
    p1[i] = new TH1F(TString::Format("%s_diffs_1d", h[i]->GetName()), "1D Pulls", 1000, -100, 100);

    for ( Int_t ix=1; ix < h[i]->GetNbinsX(); ix++ ) for ( Int_t iy=1; iy < h[i]->GetNbinsY(); iy++ ) {
        if ( h[i]->GetBinContent(ix, iy) <= 0 ) continue;
      // Find distance to nearest non-zero bin
    Double_t distance = 1e6;
      for ( Double_t r=1; r < std::max(h[i]->GetNbinsX(), h[i]->GetNbinsY()) && distance == 1e6; r += 0.5 ) {
        for ( Double_t a=0; a < 2*TMath::Pi(); a += TMath::Pi()/10/r ) {
          Int_t sx = ix + (Int_t)(r*cos(a)+0.5);
          Int_t sy = iy + (Int_t)(r*sin(a)+0.5);
          if ( sx <=0 || sy <= 0 || sx > h[i]->GetNbinsX() || sy > h[i]->GetNbinsY() || (sx == ix && sy == iy) ) continue;
          if ( h[i]->GetBinContent(sx, sy) > 0 && distance > sqrt(pow(ix-sx,2)+pow(iy-sy,2)) ) {
            distance = sqrt(pow(ix-sx,2)+pow(iy-sy,2));
          }
        }
      }
      printf("%s, distance of (%d, %d) to nearest bin: %.1f\n", h[i]->GetName(), ix, iy, distance);
      if ( distance == 1e6 ) printf("\nDISTANCE NOT FOUND\n");
      // Needed behaviour: large sigma for separated bins, negligible sigma for high-stat. bins
      //                   large stat. for separated bins, small stat. for high-stat. bins
      //                   smooth transitions between the regions
      Double_t sigma = pow(100./h[i]->GetBinContent(ix, iy), 0.5) * pow(abs(distance-0.7), 1);
      Int_t    stat  = (Int_t)( 1 + (maxStat*0.5-1)*(1+TMath::Erf((sigma-0.5)*5)) ); // stat. = [1, maxStat]
      w1[i]->SetPoint((ix-1)*h[i]->GetNbinsX() + iy-1, distance, sigma);
      w2[i]->SetPoint((ix-1)*h[i]->GetNbinsX() + iy-1, sigma, stat);
      for ( Int_t j=0; j < stat; j++ ) {
        k[i]->Fill(gRandom->Gaus(h[i]->GetXaxis()->GetBinCenter(ix), sigma*h[i]->GetXaxis()->GetBinWidth(ix)),
                   gRandom->Gaus(h[i]->GetYaxis()->GetBinCenter(iy), sigma*h[i]->GetYaxis()->GetBinWidth(iy)),
                   maxStat / stat * h[i]->GetBinContent(ix, iy)); // correct on stat being smaller than maxStat
      }
    }
    }
    TH_signalPunzi = k[0];
    TH_backgroundPunzi_prompt = k[1];
    TH_backgroundPunzi_combinatorial = k[2];
//    TH_signalPunzi_timeErr     = m_dataw_sig->createHistogram("TH_signalPunzi_timeErr",*m_timeErr,50);
//    TH_backgroundPunzi_timeErr = m_dataw_bck->createHistogram("TH_backgroundPunzi_timeErr",*m_timeErr,50);
//    if (m_massJpsiXPDF!=NULL) TH_JpsiXPunzi_timeErr = m_dataw_jpx->createHistogram("TH_JpsiXPunzi_timeErr",m_timeErr,50);

    RooDataHist* background_dataHist_prompt = new RooDataHist("background_dataHist_prompt", "background_dataHist", *m_timeErr,*m_dataw_bck_prompt);
    backgroundPunziPDF_prompt  = new RooHistPdf ("backgroundPunziPDF_prompt" , "backgroundPunziPDF"  , *m_timeErr,*background_dataHist_prompt);

    RooDataHist* background_dataHist_combinatorial = new RooDataHist("background_dataHist_combinatorial", "background_dataHist", *m_timeErr,*m_dataw_bck_combinatorial);
    backgroundPunziPDF_combinatorial  = new RooHistPdf ("backgroundPunziPDF_combinatorial" , "backgroundPunziPDF"  , *m_timeErr,*background_dataHist_combinatorial);

    RooDataHist* signal_dataHist = new RooDataHist(" signal_dataHist", " signal_dataHist", *m_timeErr,*m_dataw_sig);
    signalPunziPDF = new RooHistPdf("signalPunziPDF","signalPunziPDF",  *m_timeErr, *signal_dataHist);


    if (m_massJpsiXPDF!=NULL) {
        RooDataHist* jpsix_dataHist = new RooDataHist(" jpsix_dataHist", " jpsix_dataHist", *m_timeErr,*m_dataw_jpx);
        JpsiXPunziPDF = new RooHistPdf("JpsiXPunziPDF","JpsiXPunziPDF",  *m_timeErr, *signal_dataHist);

        TotPunziPDF = new RooAddPdf  ("TotPunziPDF", "total punzi pdf", RooArgList(*signalPunziPDF, *backgroundPunziPDF_prompt,*backgroundPunziPDF_combinatorial,*JpsiXPunziPDF),RooArgSet(*m_signalYield,*m_bkgYield_prompt,*m_bkgYield_combinatorial,*m_JpsiXYield));
    }
    else {
        TotPunziPDF = new RooAddPdf  ("TotPunziPDF", "total punzi pdf", RooArgList(*signalPunziPDF, *backgroundPunziPDF_prompt,*backgroundPunziPDF_combinatorial),RooArgSet(*m_signalYield,*m_bkgYield_prompt,*m_bkgYield_combinatorial));
    }

//    TIterator* iter2 = fitargs.createIterator();
//        for (RooAbsArg *a = (RooAbsArg *) iter2->Next(); a != 0; a = (RooAbsArg *) iter2->Next()) {
          for(auto a : fitargs){
            RooRealVar *rrv = dynamic_cast<RooRealVar*>(a);
            if(rrv) {
                TString var_name = rrv->GetName();
                if (var_name == "m_signalYield" or var_name == "m_JpsiXYield" or var_name == "m_bkgYield_prompt" or var_name == "m_bkgYield_combinatorial") continue;
                rrv->setConstant(false);rrv->Print();
            }
        }
    delete m_dataw_sig;
    delete m_dataw_bck;
    //delete m_dataw_bck_prompt;
    //delete m_dataw_bck_combinatorial;
    if (m_massJpsiXPDF!=NULL) delete m_dataw_jpx;
    RooMsgService::instance().setSilentMode(false);
    return;
}

/*void lifetime_splot::RunSBS(){
     cout << "running RunSplot" << endl;
     RooDataHist* mass_dataHist = new RooDataHist("mass_dataHist", " mass_dataHist", *m_mass,*m_data);     
     m_totalPDF->fitTo(*mass_dataHist,Extended(),RooFit::InitialHesse(kTRUE),NumCPU(8),Timer(kTRUE));

     RooFitResult *resultSimpleMass = m_totalPDF->fitTo(*m_data,Extended(),NumCPU(8),Timer(kTRUE),Save());
     
     Double_t peakVal = 0;
     RooArgList fitargs = resultSimpleMass->floatParsFinal(); 
     TIterator* iter = fitargs.createIterator();
     for (RooAbsArg *a = (RooAbsArg *) iter->Next(); a != 0; a = (RooAbsArg *) iter->Next()) {
         RooRealVar *rrv = dynamic_cast<RooRealVar*>(a);
         if(rrv) {
            TString var_name = rrv->GetName();
            if (var_name.Contains("mean")){
                peakVal=rrv->getValV();
            }
         }
     } 

     cout << "running Sbs itself" << endl;
    cout <<"Sideband definidion"<< Form("B_mass<%f || B_mass>%f",peakVal-120, peakVal+120)<<endl;
    RooDataSet* dataSidebandBoth = (RooDataSet*)m_data->reduce(Form("B_mass<%f || B_mass>%f",peakVal-120, peakVal+120));
    dataSidebandBoth->SetName("dataSidebandBoth");

    TH_signalPunzi     = (TH1*)m_data->createHistogram("TH_signalPunzi",*m_timeErr,Binning(40,0.01, .25));
    TH_backgroundPunzi = (TH1*)dataSidebandBoth->createHistogram("TH_backgroundPunzi",*m_timeErr,Binning(40,0.01, .25));
    TH_signalPunzi->Scale(1.0/TH_signalPunzi->Integral(), "width");
    TH_backgroundPunzi->Scale(1.0/TH_backgroundPunzi->Integral(), "width");
            
    if (m_massJpsiXPDF!=NULL) {
        RooDataSet* dataSidebandLeft = (RooDataSet*)m_data->reduce(Form("B_mass<%f || B_mass>%f",peakVal-120, peakVal+120));
        dataSidebandLeft->SetName("dataSidebandLeft");

        TH_JpsiXPunzi = (TH1*)dataSidebandLeft->createHistogram("TH_JpsiXPunzi",*m_timeErr,Binning(40,0.01, .25));
        TH_JpsiXPunzi->Scale(1.0/TH_JpsiXPunzi->Integral(), "width");

        //Double_t fsig = m_signalYield->getValV()/(m_signalYield->getValV()+m_bkgYield->getValV()+m_JpsiXYield->getValV());
        Double_t fbck1 = m_bkgYield->getValV()/(m_signalYield->getValV()+m_bkgYield->getValV()+m_JpsiXYield->getValV());
        Double_t fbck2 = m_JpsiXYield->getValV()/(m_signalYield->getValV()+m_bkgYield->getValV()+m_JpsiXYield->getValV());

        TH_signalPunzi->Add(TH_backgroundPunzi,-1*fbck1);
        TH_signalPunzi->Add(TH_JpsiXPunzi,-1*fbck2);
        TH_signalPunzi->Scale(1.0/TH_signalPunzi->Integral(), "width");    
        delete dataSidebandLeft;
    }
    else{
        Double_t fsig = m_signalYield->getValV()/(m_signalYield->getValV()+m_bkgYield->getValV());
        TH_signalPunzi->Add(TH_backgroundPunzi,-1*(1-fsig));
        TH_signalPunzi->Scale(1.0/TH_signalPunzi->Integral(), "width");    
    }
    
    RooDataHist* background_dataHist = new RooDataHist("background_dataHist", "background_dataHist", *m_timeErr,TH_backgroundPunzi);
    backgroundPunziPDF  = new RooHistPdf ("backgroundPunziPDF" , "backgroundPunziPDF"  , *m_timeErr,*background_dataHist);

    RooDataHist* signal_dataHist = new RooDataHist("signal_dataHist", " signal_dataHist", *m_timeErr,TH_signalPunzi);
    signalPunziPDF = new RooHistPdf("signalPunziPDF","signalPunziPDF",  *m_timeErr, *signal_dataHist);
    
    if (m_massJpsiXPDF!=NULL) {
        RooDataHist* jpsix_dataHist = new RooDataHist(" jpsix_dataHist", " jpsix_dataHist", *m_timeErr,TH_JpsiXPunzi);
        JpsiXPunziPDF = new RooHistPdf("JpsiXPunziPDF","JpsiXPunziPDF",  *m_timeErr, *signal_dataHist);
    
        TotPunziPDF = new RooAddPdf  ("TotPunziPDF", "total punzi pdf", RooArgList(*signalPunziPDF, *backgroundPunziPDF,*JpsiXPunziPDF),RooArgSet(*m_signalYield,*m_bkgYield,*m_JpsiXYield));
    }
    else {
        TotPunziPDF = new RooAddPdf  ("TotPunziPDF", "total punzi pdf", RooArgList(*signalPunziPDF, *backgroundPunziPDF),RooArgSet(*m_signalYield,*m_bkgYield));
    }
    delete dataSidebandBoth;
    return;
}*/
void lifetime_splot::PlotAndSaveResults(TString FileName = "punzi_timeErr_splot.root", TString PlotSaveName = "punzi_timeErr.png"){
    RooPlot* timeErrSimpleFrame = (RooPlot*)m_timeErr->frame();
    m_data->plotOn(timeErrSimpleFrame);
    TotPunziPDF->plotOn(timeErrSimpleFrame,LineColor(kBlue));
    TotPunziPDF->plotOn(timeErrSimpleFrame,RooFit::Components("signalPunziPDF"),LineColor(kRed));
    TotPunziPDF->plotOn(timeErrSimpleFrame,RooFit::Components("backgroundPunziPDF_prompt"),LineColor(kBlack));
    TotPunziPDF->plotOn(timeErrSimpleFrame,RooFit::Components("backgroundPunziPDF_combinatorial"),LineColor(kGray));
    if (m_massJpsiXPDF!=NULL) TotPunziPDF->plotOn(timeErrSimpleFrame,RooFit::Components("JpsiXPunziPDF"),LineColor(kGreen+1));

    RooPlot* massSimpleFrame = (RooPlot*)m_mass->frame();
    m_data->plotOn(massSimpleFrame);
    m_totalPDF->plotOn(massSimpleFrame,LineColor(kBlue));
    m_totalPDF->plotOn(massSimpleFrame,RooFit::Components(m_massSigPDF->GetName()),LineColor(kRed));
    m_totalPDF->plotOn(massSimpleFrame,RooFit::Components(m_massBckPDF_prompt->GetName()),LineColor(kBlack));
    m_totalPDF->plotOn(massSimpleFrame,RooFit::Components(m_massBckPDF_combinatorial->GetName()),LineColor(kGray));
    if (m_massJpsiXPDF!=NULL) m_totalPDF->plotOn(massSimpleFrame,RooFit::Components(m_massJpsiXPDF->GetName()),LineColor(kGreen+1));

    TCanvas* cdata = new TCanvas("sPlot","sPlot demo", 1600, 1200);
    cdata->Divide(2,1);
    cdata->cd(1);
    massSimpleFrame->Draw();

    cdata->cd(2);
    timeErrSimpleFrame->Draw();

    cdata->SaveAs(PlotSaveName);

    TFile* file_punzi = new TFile(FileName,"RECREATE") ;
    file_punzi->cd();
    TotPunziPDF       ->Write();
    signalPunziPDF    ->Write();
    backgroundPunziPDF_prompt->Write();
    backgroundPunziPDF_combinatorial->Write();
    if (m_massJpsiXPDF) JpsiXPunziPDF->Write();
    file_punzi->Close();
    
    return;
}

