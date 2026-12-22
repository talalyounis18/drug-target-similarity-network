import pandas
import numpy
import sys
import matplotlib.pyplot as plt
import chemoUtils

class Tanimoto(object):

    def __init__(self, drugs_file, targets_file, output_file):

        self.drugs_file = drugs_file

        self.targets_file = targets_file

        self.output_file = output_file

    def tanimoto_all(self):

        """This function computes the pairwise Tanimoto scores for all drugs in the
        drugs.csv file and a 1/0 to indicate whether the drugs share a target. This function
        writes this information to the fle"""

        # Read in the drugs.csv file

        drugs = pandas.read_csv(self.drugs_file)

        #Build a fingerprints lookup

        fingerprints = chemoUtils.fingerprint_lookup(self.drugs_file)

        #Build a targets lookup

        drug_targets = chemoUtils.target_lookup(self.targets_file)

        #Genrate a list of all the drugs in the drugs.csv file

        ids = list(drugs['db_id'])

        with open(self.output_file, 'w') as f:

            for i in range(len(ids)):

                #Avoid duplicate entries in output file

                for j in range(i + 1, len(ids)):

                    a = ids[i]

                    b = ids[j]

                    score = chemoUtils.tanimoto(fingerprints[a], fingerprints[b])

                    targets_a = drug_targets.get(a, set())

                    targets_b = drug_targets.get(b, set())

                    shared = 0

                    if (targets_a & targets_b):

                        shared = 1

                    #Make sure to round score to six decimal places

                    f.write(f"{a},{b},{score:.6f},{shared}\n")

    def make_histogram(self, scores, title, filename):

        """Draws a histogram of the given Tanimoto scores and saves it to filename"""

        plt.figure(figsize=(8, 5))

        plt.hist(scores, bins=numpy.linspace(0, 1, 51), color="#2a78d6",
                 edgecolor="white", linewidth=0.5)

        plt.title(title)
        plt.xlabel("Tanimoto score")
        plt.ylabel("Number of drug pairs")
        plt.xlim(0, 1)
        plt.tight_layout()
        plt.savefig(filename, dpi=150)

        #Close figure to start empty plot for the next histogram
        plt.close()

    def plot_histograms(self):

        """Reads the output file and makes the three histograms"""

        #Output file has no header, so give the columns names

        results = pandas.read_csv(self.output_file, header=None,
                                    names=["drug_a", "drug_b", "score", "shared"])

        shared = results[results["shared"] == 1]
        not_shared = results[results["shared"] == 0]

        self.make_histogram(results["score"], "All drug pairs", "all_tanimoto.png")
        self.make_histogram(shared["score"], "Drug pairs sharing a target", "shared_tanimoto.png")
        self.make_histogram(not_shared["score"], "Drug pairs with no shared target", "notshared_tanimoto.png")

def main():

    if len(sys.argv) != 4:

        print("Usage: python3 tanimoto.py <drugs.csv> <targets.csv> <outputfile.csv>")

        return

    #Create instance of Tanimoto class

    tanimotoObject = Tanimoto(sys.argv[1], sys.argv[2], sys.argv[3])

    #Write to output file

    tanimotoObject.tanimoto_all()

    #Plot histograms for Tanimoto scores (all, shared, not shared)

    tanimotoObject.plot_histograms()



if __name__ == "__main__":

    main()















