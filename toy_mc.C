
#include <TFile.h>
#include <TRandom3.h>
#include <TTree.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace std;

// --- longitudinal profile (two-component gamma) ---
static const double default_f_short  = 0.22;
static const double default_alpha_s  = 4.5;
static const double default_beta_s   = 1.9;
static const double default_alpha_l  = 1.6;
static const double default_beta_l   = 1.3;
static const double default_X0 = 0.89;
static const  double lambda_int = 20.7;       // cm
static const    double L_ecal    = 23*0.89;     // 23 X0 in PbWO4 ~ 20.5 cm
static const    double h_e = 0.55;



// --- gamma PDF ---
double gamma_pdf(double t, double alpha, double beta) {
    return std::pow(t, alpha - 1) * std::exp(-t / beta) / (std::tgamma(alpha) * beta);
}

// --- hadronic profile using mixed units (JINST 11 2016 P06013) ---
// z in cm from first interaction
double hadronic_profile(double z, double X0, double lambda_int,
                        double f_short, double alpha_s, double beta_s,
                        double alpha_l, double beta_l) {
    // short (EM-like) component in X0
    double ts = z / X0;
    double short_comp = f_short * gamma_pdf(ts, alpha_s, beta_s);

    // long (hadronic) component in lambda_int
    double tl = z / lambda_int;
    double long_comp  = (1.0 - f_short) * gamma_pdf(tl, alpha_l, beta_l);

    return short_comp + long_comp;
}

// --- trapezoidal integration ---
double integrate_profile(double z0, double z1, double X0=default_X0, double _lambda_int=lambda_int,
                         double f_short=default_f_short, double alpha_s=default_alpha_s, double beta_s=default_beta_s,
                         double alpha_l=default_alpha_l, double beta_l=default_beta_l,
                         int nsteps = 100) {
    if (z1 <= z0) return 0.0;
    double dz = (z1 - z0) / nsteps;
    double sum = 0.0;

    for (int i = 0; i <= nsteps; ++i) {
        double z = z0 + i * dz;
        double w = (i == 0 || i == nsteps) ? 0.5 : 1.0;
        sum += w * hadronic_profile(z, X0, _lambda_int,
                                    f_short, alpha_s, beta_s,
                                    alpha_l, beta_l);
    }

    return sum * dz; // fraction of shower deposited between z0 and z1
}

// --- EM fraction parametrization ---
double fEM(double E_had) {
    // E_had in GeV
    // simple logarithmic model
    return 0.11 * log(E_had/1000.) + 0.3;  // typical for PbWO4
}

// --- main function ---
double visibleE_PbWO4(double E_had, double z_start, double L_ecal, double lambda_int=20.7, double h_over_e=0.55) {
    // convert z in cm to units of lambda_int
    double t_start = z_start / lambda_int;
    double t_end   = L_ecal / lambda_int;

    // fraction of shower deposited in ECAL from z_start to end
    double frac_shower = integrate_profile(t_start, t_end);

    // EM fraction
    double f_em = fEM(E_had);
    if (f_em > 1.0) f_em = 1.0;

    // visible energy
    double E_vis = E_had * frac_shower * ( f_em + (1 - f_em) * h_over_e );

    return E_vis;
}


void toy_mc(string infile = "grouped_with_counts.root", string treename = "tree",
            string outfile = "clusters.root") {

  TFile *fin = TFile::Open(infile.c_str());
  TTree *tree = (TTree *)fin->Get(treename.c_str());

  TRandom3 rng(12345);

  const float crystal = 2.2;     // cm
  const float lambda_int = 20.0; // cm (PbWO4 approx)
  const float evis_frac = 0.3;
  const float hit_thr = 20; // MeV

  //--------------------------------------------------
  // input branches
  //--------------------------------------------------

  vector<float> *Photons_en = 0;
  vector<float> *Photons_x = 0;
  vector<float> *Photons_y = 0;
  vector<float> *Photons_z = 0;

  vector<float> *Electrons_en = 0;
  vector<float> *Electrons_x = 0;
  vector<float> *Electrons_y = 0;
  vector<float> *Electrons_z = 0;

  vector<float> *ChargedMesons_en = 0;
  vector<float> *ChargedMesons_x = 0;
  vector<float> *ChargedMesons_y = 0;
  vector<float> *ChargedMesons_z = 0;

  vector<float> *NeutralMesons_en = 0;
  vector<float> *NeutralMesons_x = 0;
  vector<float> *NeutralMesons_y = 0;
  vector<float> *NeutralMesons_z = 0;

  vector<float> *ChargedBaryons_en = 0;
  vector<float> *ChargedBaryons_x = 0;
  vector<float> *ChargedBaryons_y = 0;
  vector<float> *ChargedBaryons_z = 0;

  vector<float> *NeutralBaryons_en = 0;
  vector<float> *NeutralBaryons_x = 0;
  vector<float> *NeutralBaryons_y = 0;
  vector<float> *NeutralBaryons_z = 0;

  tree->SetBranchAddress("Photons_en", &Photons_en);
  tree->SetBranchAddress("Photons_x", &Photons_x);
  tree->SetBranchAddress("Photons_y", &Photons_y);
  tree->SetBranchAddress("Photons_z", &Photons_z);

  tree->SetBranchAddress("Electrons_en", &Electrons_en);
  tree->SetBranchAddress("Electrons_x", &Electrons_x);
  tree->SetBranchAddress("Electrons_y", &Electrons_y);
  tree->SetBranchAddress("Electrons_z", &Electrons_z);

  tree->SetBranchAddress("ChargedMesons_en", &ChargedMesons_en);
  tree->SetBranchAddress("ChargedMesons_x", &ChargedMesons_x);
  tree->SetBranchAddress("ChargedMesons_y", &ChargedMesons_y);
  tree->SetBranchAddress("ChargedMesons_z", &ChargedMesons_z);

  tree->SetBranchAddress("NeutralMesons_en", &NeutralMesons_en);
  tree->SetBranchAddress("NeutralMesons_x", &NeutralMesons_x);
  tree->SetBranchAddress("NeutralMesons_y", &NeutralMesons_y);
  tree->SetBranchAddress("NeutralMesons_z", &NeutralMesons_z);

  tree->SetBranchAddress("ChargedBaryons_en", &ChargedBaryons_en);
  tree->SetBranchAddress("ChargedBaryons_x", &ChargedBaryons_x);
  tree->SetBranchAddress("ChargedBaryons_y", &ChargedBaryons_y);
  tree->SetBranchAddress("ChargedBaryons_z", &ChargedBaryons_z);

  tree->SetBranchAddress("NeutralBaryons_en", &NeutralBaryons_en);
  tree->SetBranchAddress("NeutralBaryons_x", &NeutralBaryons_x);
  tree->SetBranchAddress("NeutralBaryons_y", &NeutralBaryons_y);
  tree->SetBranchAddress("NeutralBaryons_z", &NeutralBaryons_z);

  TFile *fout = new TFile(outfile.c_str(), "RECREATE");
  TTree *out = tree->CloneTree(0);

  //--------------------------------------------------
  // GenParticles
  //--------------------------------------------------

  vector<int> GenPart_type;
  vector<float> GenPart_E;
  vector<float> GenPart_x;
  vector<float> GenPart_y;
  vector<float> GenPart_z;

  //--------------------------------------------------
  // clusters
  //--------------------------------------------------

  vector<int> Clus_type;
  vector<float> Clus_E;
  vector<float> Clus_x;
  vector<float> Clus_y;
  vector<float> Clus_zstart;
  vector<int> Clus_genIndex;

  //--------------------------------------------------
  // hits
  //--------------------------------------------------

  vector<int> Hit_ix;
  vector<int> Hit_iy;
  vector<float> Hit_E;
  vector<int> Hit_clusterIndex;

  //--------------------------------------------------
  vector<int> CumulativeHits_ix;
  vector<int> CumulativeHits_iy;
  vector<float> CumulativeHits_E;

  out->Branch("CumulativeHits_ix", &CumulativeHits_ix);
  out->Branch("CumulativeHits_iy", &CumulativeHits_iy);
  out->Branch("CumulativeHits_E", &CumulativeHits_E);
  out->Branch("GenPart_type", &GenPart_type);
  out->Branch("GenPart_E", &GenPart_E);
  out->Branch("GenPart_x", &GenPart_x);
  out->Branch("GenPart_y", &GenPart_y);
  out->Branch("GenPart_z", &GenPart_z);

  out->Branch("Clus_type", &Clus_type);
  out->Branch("Clus_E", &Clus_E);
  out->Branch("Clus_x", &Clus_x);
  out->Branch("Clus_y", &Clus_y);
  out->Branch("Clus_zstart", &Clus_zstart);
  out->Branch("Clus_genIndex", &Clus_genIndex);

  out->Branch("Hit_ix", &Hit_ix);
  out->Branch("Hit_iy", &Hit_iy);
  out->Branch("Hit_E", &Hit_E);
  out->Branch("Hit_clusterIndex", &Hit_clusterIndex);

  //--------------------------------------------------

  auto makeCluster = [&](float E, float x, float y, bool isEM, int genIndex) {

      cout << "isEM: " << isEM << " , E: " << E << endl;
      int clusIndex = Clus_E.size();

      // --- visible energy ---
      float visibleE = E;
      float sigma_lateral = isEM ? crystal/1.6 : crystal/1.6*2; // base lateral sigma

      double z_start = -1;

      if (!isEM) {

        // sample interaction depth
        z_start = rng.Exp(lambda_int);
        cout << "z_start: " << z_start << endl;
        // if it interacts inside ECAL
        if (z_start <= L_ecal) {
                // compute visible energy fraction for hadron
            visibleE = visibleE_PbWO4(E, z_start, L_ecal, lambda_int, h_e); // e.g., from JINST 11(2016)P06013

            // scale lateral sigma by geometrical factor depending on z_start
            float f_geom = TMath::Min(1.0, (L_ecal - z_start)/lambda_int);
            sigma_lateral *= f_geom;
            cout << "visibleE: " << visibleE << " , sigma_lateral: " << sigma_lateral << endl;;
        }

        else {
          // hadron does not interact → zero energy
          return;
        }
      }

      // --- register cluster ---
      Clus_type.push_back(isEM ? 0 : 1);
      Clus_E.push_back(visibleE);
      Clus_x.push_back(x);
      Clus_y.push_back(y);
      Clus_zstart.push_back(z_start);
      Clus_genIndex.push_back(genIndex);

      // --- loop over crystals in XY ---
      int nx_min = int(floor((x - 5*sigma_lateral)/crystal));
      int nx_max = int(floor((x + 5*sigma_lateral)/crystal));
      int ny_min = int(floor((y - 5*sigma_lateral)/crystal));
      int ny_max = int(floor((y + 5*sigma_lateral)/crystal));

      double frac_tot = 0;
      for (int ix = nx_min; ix <= nx_max; ix++) {
          for (int iy = ny_min; iy <= ny_max; iy++) {

              float cx = (ix + 0.5f)*crystal;
              float cy = (iy + 0.5f)*crystal;

              // 2D Gaussian fraction
              float dx = cx - x;
              float dy = cy - y;
              float r2 = dx*dx + dy*dy;
              float frac = exp(-0.5*r2/(sigma_lateral*sigma_lateral)) / (2*M_PI*sigma_lateral*sigma_lateral);
              frac *= crystal * crystal; // account for area
              frac_tot += frac;
              float e_hit = visibleE * frac;

              if (e_hit < hit_thr) continue;

              Hit_ix.push_back(ix);
              Hit_iy.push_back(iy);
              Hit_E.push_back(e_hit);
              Hit_clusterIndex.push_back(clusIndex);
          }
      }
      cout << "DEBUG: frac tot: " << frac_tot << endl;
  };

  //--------------------------------------------------

  Long64_t N = tree->GetEntries();

  for (Long64_t ie = 0; ie < N; ie++) {

    cout << endl << endl;
    cout << "EVENT: " << ie << endl;
    tree->GetEntry(ie);

    GenPart_type.clear();
    GenPart_E.clear();
    GenPart_x.clear();
    GenPart_y.clear();
    GenPart_z.clear();

    Clus_type.clear();
    Clus_E.clear();
    Clus_x.clear();
    Clus_y.clear();
    Clus_zstart.clear();
    Clus_genIndex.clear();

    Hit_ix.clear();
    Hit_iy.clear();
    Hit_E.clear();
    Hit_clusterIndex.clear();

    //---------------------------------------
    // photons
    //---------------------------------------

    for (unsigned i = 0; i < Photons_en->size(); i++) {

      int g = GenPart_type.size();

      GenPart_type.push_back(0);
      GenPart_E.push_back((*Photons_en)[i]);
      GenPart_x.push_back((*Photons_x)[i]);
      GenPart_y.push_back((*Photons_y)[i]);
      GenPart_z.push_back((*Photons_z)[i]);

      makeCluster((*Photons_en)[i], (*Photons_x)[i], (*Photons_y)[i], true, g);
    }

    //---------------------------------------
    // electrons
    //---------------------------------------

    for (unsigned i = 0; i < Electrons_en->size(); i++) {

      int g = GenPart_type.size();

      GenPart_type.push_back(1);
      GenPart_E.push_back((*Electrons_en)[i]);
      GenPart_x.push_back((*Electrons_x)[i]);
      GenPart_y.push_back((*Electrons_y)[i]);
      GenPart_z.push_back((*Electrons_z)[i]);

      makeCluster((*Electrons_en)[i], (*Electrons_x)[i], (*Electrons_y)[i],
                  true, g);
    }

    //---------------------------------------
    // hadrons
    //---------------------------------------

    auto hadloop = [&](vector<float> *en, vector<float> *x, vector<float> *y,
                       vector<float> *z, int type) {
      for (unsigned i = 0; i < en->size(); i++) {

        int g = GenPart_type.size();

        GenPart_type.push_back(type);
        GenPart_E.push_back((*en)[i]);
        GenPart_x.push_back((*x)[i]);
        GenPart_y.push_back((*y)[i]);
        GenPart_z.push_back((*z)[i]);

        makeCluster((*en)[i], (*x)[i], (*y)[i], false, g);
      }
    };

    hadloop(ChargedMesons_en, ChargedMesons_x, ChargedMesons_y, ChargedMesons_z,
            2);
    hadloop(NeutralMesons_en, NeutralMesons_x, NeutralMesons_y, NeutralMesons_z,
            3);
    hadloop(ChargedBaryons_en, ChargedBaryons_x, ChargedBaryons_y,
            ChargedBaryons_z, 4);
    hadloop(NeutralBaryons_en, NeutralBaryons_x, NeutralBaryons_y,
            NeutralBaryons_z, 5);

    // --- compute cumulative hits per crystal ---
    CumulativeHits_ix.clear();
    CumulativeHits_iy.clear();
    CumulativeHits_E.clear();

    map<pair<int,int>, float> hitmap;  // (ix,iy) -> summed energy

    for (size_t h = 0; h < Hit_E.size(); ++h) {
        pair<int,int> key(Hit_ix[h], Hit_iy[h]);
        hitmap[key] += Hit_E[h];
    }

    // flatten map into vectors
    for (auto &kv : hitmap) {
        CumulativeHits_ix.push_back(kv.first.first);
        CumulativeHits_iy.push_back(kv.first.second);
        CumulativeHits_E.push_back(kv.second);
    }

    out->Fill();
  }

  out->Write();
  fout->Close();
}
