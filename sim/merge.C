#include <TFileMerger.h>
#include <iostream>

void merge()
{
    TFileMerger merger;

    // Output file
    merger.OutputFile("quasi_merged.root", "RECREATE");

    // Input files
    merger.AddFile("quasi.root");
    merger.AddFile("quasi_p_pd.root");

    // Perform the merge
    if (!merger.Merge()) {
        std::cerr << "Error: merging failed!" << std::endl;
        return;
    }

    std::cout << "Successfully merged files into quasi_merged.root"
              << std::endl;
}
