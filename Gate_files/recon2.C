#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <algorithm>

#include <TFile.h>
#include <TTree.h>

struct PhotonRecord {
    double absTimeSec;
    double tofGeo;
    float eKine;
    float posX;
    float posY;
    float posZ;
    float xDir;
    float yDir;
    float zDir;
    double thetaDeg;
};

void recon2() {

    // ------------------------------------------------------------
    // Open ROOT file
    // ------------------------------------------------------------
    TFile *file = TFile::Open("output2.root", "READ");
    if (!file || file->IsZombie()) {
        std::cerr << "Error: Could not open file." << std::endl;
        return;
    }

    TTree *tree = dynamic_cast<TTree*>(file->Get("PhaseSpace"));
    if (!tree) {
        std::cerr << "Error: Could not find TTree 'PhaseSpace'." << std::endl;
        file->Close();
        return;
    }

    Long64_t nentries = tree->GetEntries();
    std::cout << "Total entries found in TTree: " << nentries << std::endl;

    // ------------------------------------------------------------
    // Bind branches using standard SetBranchAddress
    // ------------------------------------------------------------
    Double_t timeVal = 0;
    Float_t  eKine = 0, posX = 0, posY = 0, posZ = 0;
    Float_t  xDir = 0, yDir = 0, zDir = 0;

    tree->SetBranchAddress("Time",  &timeVal);
    tree->SetBranchAddress("Ekine", &eKine);
    tree->SetBranchAddress("X",     &posX);
    tree->SetBranchAddress("Y",     &posY);
    tree->SetBranchAddress("Z",     &posZ);
    tree->SetBranchAddress("dX",    &xDir);
    tree->SetBranchAddress("dY",    &yDir);
    tree->SetBranchAddress("dZ",    &zDir);

    const double PI = 3.14159265358979323846;
    const double C_SPEED_MM_NS = 299.792458;

    std::vector<PhotonRecord> records;
    records.reserve(nentries);

    std::cout << "Processing " << nentries << " entries..." << std::endl;

    // ------------------------------------------------------------
    // Loop explicitly through ALL entries
    // ------------------------------------------------------------
    for (Long64_t i = 0; i < nentries; ++i) {
        tree->GetEntry(i);

        double absTimeSec = timeVal / 1.0e9;

        // Dynamic source position tracking (mm)
        double sourceX = -135.0;
        double sourceY = -135.0 + (8.71 * absTimeSec);
        double sourceZ = 250.0;

        double dx = posX - sourceX;
        double dy = posY - sourceY;
        double dz = posZ - sourceZ;

        double distance = std::sqrt(dx * dx + dy * dy + dz * dz);
        double tofGeo   = distance / C_SPEED_MM_NS;

        double directionMagnitude = std::sqrt(xDir * xDir + yDir * yDir + zDir * zDir);
        double nz = (directionMagnitude > 0.0) ? (zDir / directionMagnitude) : 0.0;

        if (nz > 1.0)  nz = 1.0;
        if (nz < -1.0) nz = -1.0;

        double thetaDeg = std::acos(nz) * 180.0 / PI;

        records.push_back({
            absTimeSec, tofGeo, eKine, posX, posY, posZ,
            xDir, yDir, zDir, thetaDeg
        });
    }

    file->Close();

    std::cout << "Successfully read " << records.size() << " records." << std::endl;
    std::cout << "Sorting records chronologically..." << std::endl;

    // Sort chronologically by time
    std::sort(records.begin(), records.end(), [](const PhotonRecord& a, const PhotonRecord& b) {
        return a.absTimeSec < b.absTimeSec;
    });

    // ------------------------------------------------------------
    // Write sorted entries to file (cambiar nombre de .txt de ser necesario)
    // ------------------------------------------------------------
    std::ofstream outFile("output_raw_70kVp.txt");
    if (!outFile.is_open()) {
        std::cerr << "Error creating output file." << std::endl;
        return;
    }

    outFile << std::left
            << std::setw(15) << "AbsTime(s)"
            << std::setw(15) << "TOF_Geo(ns)"
            << std::setw(15) << "Ekine(MeV)"
            << std::setw(15) << "PosX(mm)"
            << std::setw(15) << "PosY(mm)"
            << std::setw(15) << "PosZ(mm)"
            << std::setw(15) << "XDirection"
            << std::setw(15) << "YDirection"
            << std::setw(15) << "ZDirection"
            << std::setw(15) << "Theta(deg)" << "\n";

    outFile << std::left << std::fixed << std::setprecision(6);

    for (const auto& rec : records) {
        outFile << std::setw(15) << rec.absTimeSec
                << std::setw(15) << rec.tofGeo
                << std::setw(15) << rec.eKine
                << std::setw(15) << rec.posX
                << std::setw(15) << rec.posY
                << std::setw(15) << rec.posZ
                << std::setw(15) << rec.xDir
                << std::setw(15) << rec.yDir
                << std::setw(15) << rec.zDir
                << std::setw(15) << rec.thetaDeg << "\n";
    }

    outFile.close();
    std::cout << "Done! All " << records.size() << " entries written to output_raw_70kVp.txt" << std::endl;
}
