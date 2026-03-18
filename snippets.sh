root $1 << EOF
  tree->SetAlias("theta0", "acos( (2*Photons_z[0]) / sqrt(Photons_x[0]*Photons_x[0] + Photons_y[0]*Photons_y[0] + (2*Photons_z[0])*(2*Photons_z[0])) )");
  tree->SetAlias("eta0", "-log(tan(theta0/2))");
  tree->SetAlias("pt0", "Photons_en[0]*sin(theta0)");
  tree->SetAlias("phi0", "atan2(Photons_y[0], Photons_x[0])");
  tree->SetAlias("theta1", "acos( (2*Photons_z[1]) / sqrt(Photons_x[1]*Photons_x[1] + Photons_y[1]*Photons_y[1] + (2*Photons_z[1])*(2*Photons_z[1])) )");
  tree->SetAlias("eta1", "-log(tan(theta1/2))");
  tree->SetAlias("pt1", "Photons_en[1]*sin(theta1)");
  tree->SetAlias("phi1", "atan2(Photons_y[1], Photons_x[1])");
  tree->SetAlias("PhotonPair_mass", "sqrt(2*pt0*pt1*(cosh(eta0-eta1)-cos(phi0-phi1)))");

  tree->SetAlias("rms", "sqrt(Sum\$(CumulativeHits_E*(pow((CumulativeHits_ix+0.5)*2.2-Sum\$(CumulativeHits_E*(CumulativeHits_ix+0.5)*2.2)/Sum\$(CumulativeHits_E),2)+pow((CumulativeHits_iy+0.5)*2.2-Sum\$(CumulativeHits_E*(CumulativeHits_iy+0.5)*2.2)/Sum\$(CumulativeHits_E),2)))/Sum\$(CumulativeHits_E))");

  tree->SetAlias("preshower_flag", "(n_Photons+n_Electrons) > 0");

  tree->SetAlias("leading_diphoton_dr", "sqrt(pow(Photons_x[0]-Photons_x[1], 2) + pow(Photons_y[0]-Photons_y[1], 2)) > 2*2.2");
  tree->SetAlias("leading_diphoton_acceptance",  "abs(Photons_x[0]) < 4*2.2 && abs(Photons_x[1]) < 4*2.2 && abs(Photons_y[0]) < 4*2.2 && abs(Photons_y[1]) < 4*2.2");
  tree->SetAlias("track_selection_0_or_1", "nChargedMerged <= 1");
  tree->SetAlias("generic_selection", "track_selection_0_or_1 && leading_diphoton_dr && leading_diphoton_acceptance");

  tree->SetAlias("no_preshower_selection", "rms > 2 && generic_selection");
  tree->SetAlias("preshower_selection", "preshower_flag && no_preshower_selection");


  TCanvas *c = new TCanvas("c","c",800,700);

  std::vector<TString> selections = {
    "preshower_selection",
    "no_preshower_selection"
  };

  for (int s = 0; s < selections.size(); s++) {

    TString sel = selections[s];

    // Build a unique event list name per selection
    TString elist_name = Form("elist_%d", s);

    tree->Draw(Form(">>%s", elist_name.Data()), sel);
    TEventList *elist = (TEventList*)gDirectory->Get(elist_name);

    int N = elist->GetN();

    for (int j = 0; j < N; j++) {

      int i = elist->GetEntry(j);

      c->Clear();

      TString drawcmd =
        "CumulativeHits_iy:CumulativeHits_ix>>h(10,-5,5,10,-5,5)";

      TString cut =
        Form("CumulativeHits_E * (Entry\$==%d)", i);

      tree->Draw(drawcmd, cut, "zcol");

      c->SaveAs(Form("events/sel%d_event_%05d.pdf", s, i));
    }

    delete elist;
  }

EOF
