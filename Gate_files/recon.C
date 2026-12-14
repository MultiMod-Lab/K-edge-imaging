#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>

#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

void recon() {

    // ------------------------------------------------------------
    // Open ROOT file
    // ------------------------------------------------------------
    TFile *file = TFile::Open("output2.root", "READ");

    if (!file || file->IsZombie()) {
        std::cerr << "Error: Could not open file." << std::endl;
        return;
    }


    // ------------------------------------------------------------
    // Retrieve PhaseSpace tree
    // ------------------------------------------------------------
    TTree *tree = dynamic_cast<TTree*>(file->Get("PhaseSpace"));

    if (!tree) {
        std::cerr << "Error: Could not find TTree 'PhaseSpace'."
                  << std::endl;

        file->Close();
        return;
    }


    // ------------------------------------------------------------
    // Determine whether input-time branch is TIn or TProd
    // ------------------------------------------------------------
    const char* inBranchName = nullptr;

    if (tree->GetBranch("TIn")) {
        inBranchName = "TIn";
    }
    else if (tree->GetBranch("TProd")) {
        inBranchName = "TProd";
    }
    else {
        std::cerr << "Error: Neither TIn nor TProd branch exists."
                  << std::endl;

        file->Close();
        return;
    }


    // ------------------------------------------------------------
    // Check required branches
    // ------------------------------------------------------------
    const char* requiredBranches[] = {
        "TOut",
        "Ekine",
        "XDirection",
        "YDirection",
        "ZDirection"
    };

    for (const char* branchName : requiredBranches) {

        if (!tree->GetBranch(branchName)) {

            std::cerr
                << "Error: Branch '"
                << branchName
                << "' does not exist in PhaseSpace."
                << std::endl;

            file->Close();
            return;
        }
    }


    // ------------------------------------------------------------
    // Open output text file
    // ------------------------------------------------------------
    std::ofstream outFile("output_photons2.txt");

    if (!outFile.is_open()) {

        std::cerr
            << "Error: Could not create output text file."
            << std::endl;

        file->Close();
        return;
    }


    // ------------------------------------------------------------
    // Write output header
    // ------------------------------------------------------------
    outFile
        << std::left
        << std::setw(15) << "TIn(ns)"
        << std::setw(15) << "TOut(ns)"
        << std::setw(15) << "TOF(ns)"
        << std::setw(15) << "Ekine(MeV)"
        << std::setw(15) << "XDirection"
        << std::setw(15) << "YDirection"
        << std::setw(15) << "ZDirection"
        << std::setw(15) << "Theta(deg)"
        << "\n";


    // ------------------------------------------------------------
    // Initialize TTreeReader
    // ------------------------------------------------------------
    TTreeReader reader(tree);


    // ------------------------------------------------------------
    // Bind branches
    // ------------------------------------------------------------
    TTreeReaderValue<Float_t> tOut(
        reader,
        "TOut"
    );

    TTreeReaderValue<Float_t> tIn(
        reader,
        inBranchName
    );

    TTreeReaderValue<Float_t> eKine(
        reader,
        "Ekine"
    );

    TTreeReaderValue<Float_t> xDir(
        reader,
        "XDirection"
    );

    TTreeReaderValue<Float_t> yDir(
        reader,
        "YDirection"
    );

    TTreeReaderValue<Float_t> zDir(
        reader,
        "ZDirection"
    );


    // ------------------------------------------------------------
    // Constants
    // ------------------------------------------------------------
    const double PI = 3.14159265358979323846;


    // ------------------------------------------------------------
    // Entry counter
    // ------------------------------------------------------------
    size_t count = 0;


    // ------------------------------------------------------------
    // Loop through detected photons
    // ------------------------------------------------------------
    while (reader.Next()) {

        float currentTIn   = *tIn;
        float currentTOut  = *tOut;
        float currentEkine = *eKine;

        float currentXDir = *xDir;
        float currentYDir = *yDir;
        float currentZDir = *zDir;


        // --------------------------------------------------------
        // Time of flight
        // --------------------------------------------------------
        float tof = currentTOut - currentTIn;


        // --------------------------------------------------------
        // Normalize direction vector
        //
        // Normally GATE already stores a normalized direction
        // vector, but normalization here makes the calculation
        // safer.
        // --------------------------------------------------------
        double directionMagnitude =
            std::sqrt(
                currentXDir * currentXDir +
                currentYDir * currentYDir +
                currentZDir * currentZDir
            );


        double nx = 0.0;
        double ny = 0.0;
        double nz = 0.0;


        if (directionMagnitude > 0.0) {

            nx = currentXDir / directionMagnitude;
            ny = currentYDir / directionMagnitude;
            nz = currentZDir / directionMagnitude;
        }


        // --------------------------------------------------------
        // Protect acos() against numerical values slightly outside
        // [-1, 1]
        // --------------------------------------------------------
        if (nz > 1.0)
            nz = 1.0;

        if (nz < -1.0)
            nz = -1.0;


        // --------------------------------------------------------
        // Scattering angle
        //
        // Assumption:
        // Incident photon direction = +Z
        //
        // Incident vector:
        //      u0 = (0, 0, 1)
        //
        // Detected photon vector:
        //      u = (nx, ny, nz)
        //
        // cos(theta) = u0 dot u = nz
        //
        // Therefore:
        //      theta = acos(nz)
        // --------------------------------------------------------
        double thetaRad = std::acos(nz);

        double thetaDeg =
            thetaRad * 180.0 / PI;


        // --------------------------------------------------------
        // Write data
        // --------------------------------------------------------
        outFile
            << std::left
            << std::setw(15) << currentTIn
            << std::setw(15) << currentTOut
            << std::setw(15) << tof
            << std::setw(15) << currentEkine
            << std::setw(15) << currentXDir
            << std::setw(15) << currentYDir
            << std::setw(15) << currentZDir
            << std::setw(15) << thetaDeg
            << "\n";


        count++;
    }


    // ------------------------------------------------------------
    // Close files
    // ------------------------------------------------------------
    outFile.close();
    file->Close();


    // ------------------------------------------------------------
    // Final message
    // ------------------------------------------------------------
    std::cout
        << "Successfully processed "
        << count
        << " photon entries."
        << std::endl;

    std::cout
        << "Results saved to: output_photons2.txt"
        << std::endl;
}