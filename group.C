#include <TFile.h>
#include <TTree.h>
#include <vector>
#include <cmath>
#include <algorithm>
#include <set>
#include <iostream>

struct Particle {
    float en, x, y, z, theta, phi;
    int pdg, charge;
};

void group(const char* infile="input.root", const char* treename="tree") {

    // --- Open input file ---
    TFile *f = TFile::Open(infile);
    if (!f || f->IsZombie()) { std::cerr << "Cannot open file\n"; return; }
    TTree *tree = (TTree*)f->Get(treename);
    if (!tree) { std::cerr << "Cannot find tree\n"; return; }

    // --- Input branches ---
    const int MAXN=1000;
    Int_t n;
    Float_t phi[MAXN], theta[MAXN], en[MAXN], mass[MAXN];
    Float_t x[MAXN], y[MAXN], z[MAXN];
    Float_t part[MAXN], charge[MAXN];

    tree->SetBranchAddress("n",&n);
    tree->SetBranchAddress("phi",phi);
    tree->SetBranchAddress("theta",theta);
    tree->SetBranchAddress("en",en);
    tree->SetBranchAddress("mass",mass);
    tree->SetBranchAddress("x",x);
    tree->SetBranchAddress("y",y);
    tree->SetBranchAddress("z",z);
    tree->SetBranchAddress("part",part);
    tree->SetBranchAddress("charge",charge);

    // --- Output file/tree ---
    TFile *outf = new TFile("grouped_with_counts.root","RECREATE");
    TTree *outtree = tree->CloneTree(0); // keep original branches

    // --- New branches ---
    std::vector<float> cm_en, cm_x, cm_y, cm_z;
    std::vector<float> nm_en, nm_x, nm_y, nm_z;
    std::vector<float> cb_en, cb_x, cb_y, cb_z;
    std::vector<float> nb_en, nb_x, nb_y, nb_z;
    std::vector<float> mu_en, mu_x, mu_y, mu_z;
    std::vector<float> ele_en, ele_x, ele_y, ele_z;
    std::vector<float> pho_en, pho_x, pho_y, pho_z;

    int nChargedMerged;
    int n_ChargedMesons, n_NeutralMesons, n_ChargedBaryons, n_NeutralBaryons;
    int n_Muons, n_Electrons, n_Photons;

    outtree->Branch("nChargedMerged",&nChargedMerged);
    outtree->Branch("n_ChargedMesons",&n_ChargedMesons);
    outtree->Branch("n_NeutralMesons",&n_NeutralMesons);
    outtree->Branch("n_ChargedBaryons",&n_ChargedBaryons);
    outtree->Branch("n_NeutralBaryons",&n_NeutralBaryons);
    outtree->Branch("n_Muons",&n_Muons);
    outtree->Branch("n_Electrons",&n_Electrons);
    outtree->Branch("n_Photons",&n_Photons);

    outtree->Branch("ChargedMesons_en",&cm_en);
    outtree->Branch("ChargedMesons_x",&cm_x);
    outtree->Branch("ChargedMesons_y",&cm_y);
    outtree->Branch("ChargedMesons_z",&cm_z);
    outtree->Branch("NeutralMesons_en",&nm_en);
    outtree->Branch("NeutralMesons_x",&nm_x);
    outtree->Branch("NeutralMesons_y",&nm_y);
    outtree->Branch("NeutralMesons_z",&nm_z);
    outtree->Branch("ChargedBaryons_en",&cb_en);
    outtree->Branch("ChargedBaryons_x",&cb_x);
    outtree->Branch("ChargedBaryons_y",&cb_y);
    outtree->Branch("ChargedBaryons_z",&cb_z);
    outtree->Branch("NeutralBaryons_en",&nb_en);
    outtree->Branch("NeutralBaryons_x",&nb_x);
    outtree->Branch("NeutralBaryons_y",&nb_y);
    outtree->Branch("NeutralBaryons_z",&nb_z);
    outtree->Branch("Muons_en",&mu_en);
    outtree->Branch("Muons_x",&mu_x);
    outtree->Branch("Muons_y",&mu_y);
    outtree->Branch("Muons_z",&mu_z);
    outtree->Branch("Electrons_en",&ele_en);
    outtree->Branch("Electrons_x",&ele_x);
    outtree->Branch("Electrons_y",&ele_y);
    outtree->Branch("Electrons_z",&ele_z);
    outtree->Branch("Photons_en",&pho_en);
    outtree->Branch("Photons_x",&pho_x);
    outtree->Branch("Photons_y",&pho_y);
    outtree->Branch("Photons_z",&pho_z);

    // --- Loop over events ---
    Long64_t nentries = tree->GetEntries();
    for(Long64_t ev=0; ev<nentries; ++ev){
        tree->GetEntry(ev);

        // --- Merge charged particles (3 mm) ---
        std::vector<int> charged_idx;
        for(int i=0;i<n;i++){
            int c = static_cast<int>(charge[i]);
            if(c!=0) charged_idx.push_back(i);
        }

        int N = charged_idx.size();
        std::vector<int> parent(N);
        for(int i=0;i<N;i++) parent[i]=i;

        auto Find=[&](int a){while(parent[a]!=a)a=parent[a];return a;};
        auto Union=[&](int a,int b){int ra=Find(a);int rb=Find(b);if(ra!=rb) parent[rb]=ra;};

        const double R2=9.0; // 3mm squared
        for(int i=0;i<N;i++){
            for(int j=i+1;j<N;j++){
                int ii=charged_idx[i]; int jj=charged_idx[j];
                double dx=x[ii]-x[jj], dy=y[ii]-y[jj], dz=z[ii]-z[jj];
                if(dx*dx+dy*dy+dz*dz<R2) Union(i,j);
            }
        }

        std::set<int> clusters;
        for(int i=0;i<N;i++) clusters.insert(Find(i));
        nChargedMerged = clusters.size();

        // --- Clear vectors and counters ---
        cm_en.clear(); cm_x.clear(); cm_y.clear(); cm_z.clear();
        nm_en.clear(); nm_x.clear(); nm_y.clear(); nm_z.clear();
        cb_en.clear(); cb_x.clear(); cb_y.clear(); cb_z.clear();
        nb_en.clear(); nb_x.clear(); nb_y.clear(); nb_z.clear();
        mu_en.clear(); mu_x.clear(); mu_y.clear(); mu_z.clear();
        ele_en.clear(); ele_x.clear(); ele_y.clear(); ele_z.clear();
        pho_en.clear(); pho_x.clear(); pho_y.clear(); pho_z.clear();

        n_ChargedMesons=0; n_NeutralMesons=0;
        n_ChargedBaryons=0; n_NeutralBaryons=0;
        n_Muons=0; n_Electrons=0; n_Photons=0;

        // --- Classify particles ---
        for(int i=0;i<n;i++){
            int pdg = static_cast<int>(part[i]);
            int c   = static_cast<int>(charge[i]);
            Particle p = {en[i],float(x[i]/10*1.8/5),float(y[i]/10*1.8/5),float(z[i]*1.8/5*2),theta[i],phi[i],pdg,c};

            int apdg = std::abs(pdg);
            if(pdg==22){ pho_en.push_back(p.en); pho_x.push_back(p.x); pho_y.push_back(p.y); pho_z.push_back(p.z); n_Photons++; }
            else if(apdg==11){ ele_en.push_back(p.en); ele_x.push_back(p.x); ele_y.push_back(p.y); ele_z.push_back(p.z); n_Electrons++; }
            else if(apdg==13){ mu_en.push_back(p.en); mu_x.push_back(p.x); mu_y.push_back(p.y); mu_z.push_back(p.z); n_Muons++; }
            else if(apdg<100){ // light hadrons
                if(c!=0){ cm_en.push_back(p.en); cm_x.push_back(p.x); cm_y.push_back(p.y); cm_z.push_back(p.z); n_ChargedMesons++; }
                else{ nm_en.push_back(p.en); nm_x.push_back(p.x); nm_y.push_back(p.y); nm_z.push_back(p.z); n_NeutralMesons++; }
            }
            else{ // heavier PDG
                if(c!=0){ cb_en.push_back(p.en); cb_x.push_back(p.x); cb_y.push_back(p.y); cb_z.push_back(p.z); n_ChargedBaryons++; }
                else{ nb_en.push_back(p.en); nb_x.push_back(p.x); nb_y.push_back(p.y); nb_z.push_back(p.z); n_NeutralBaryons++; }
            }
        }

        // --- Sort by energy descending ---
        auto sort_vector=[&](std::vector<float> &en, std::vector<float> &x, std::vector<float> &y, std::vector<float> &z){
            std::vector<size_t> idx(en.size());
            for(size_t i=0;i<en.size();i++) idx[i]=i;
            std::sort(idx.begin(),idx.end(),[&](size_t a,size_t b){return en[a]>en[b];});
            std::vector<float> en_new,x_new,y_new,z_new;
            for(auto i:idx){ en_new.push_back(en[i]); x_new.push_back(x[i]); y_new.push_back(y[i]); z_new.push_back(z[i]); }
            en.swap(en_new); x.swap(x_new); y.swap(y_new); z.swap(z_new);
        };

        sort_vector(cm_en,cm_x,cm_y,cm_z);
        sort_vector(nm_en,nm_x,nm_y,nm_z);
        sort_vector(cb_en,cb_x,cb_y,cb_z);
        sort_vector(nb_en,nb_x,nb_y,nb_z);
        sort_vector(mu_en,mu_x,mu_y,mu_z);
        sort_vector(ele_en,ele_x,ele_y,ele_z);
        sort_vector(pho_en,pho_x,pho_y,pho_z);

        // --- Fill tree ---
        outtree->Fill();
    }

    outf->Write();
    outf->Close();
    f->Close();

    std::cout << "Grouped tree with counts written to grouped_with_counts.root" << std::endl;
}
