#For this pipeline anaylsis '--input_dir' is used: So Input .tsv files may be located in a separate folder from this script ( and during evaluation, unseen .tsv files may be placed in any directory). Using --input.dir lets the script run from any working directory without hardcoding file paths or moving the script into different folder
#Working principle on terminal : python3 'python script name' --input.dir /path/to/ '.tsv folder name' Or, if current directory already contains an 'input' folder then - python3 'script name' --input_dir input.


#Importing the pandas library, which is the core data manipulation and analysis tools
import pandas as pd

#Importing NumPy for mathematical calculations and handling array/logarithmic operations
import numpy as np

#Importing Matplotlib pyplot for creating academic-standard plots (Volcano, MA, Histograms)
import matplotlib.pyplot as plt

#Importing Seaborn for advanced data visualization(specifically used here for Heatmaps)
import seaborn as sns

#Import Path for creating output paths and folders
from pathlib import Path

#Import argparse for parsing command-line arguments (enables dynamic folder naming for evaluation)
import argparse


#A function is used to avoid writing duplicate blocks of code for different files
#These are custom parameter names chosen for clarity
def analyze_deseq2(input_file, condition_title, output_file, prefix):

    #Print a clean, formatted header using single function with newline characters (\n)
    print(f"{'='*53}\nProcessing: {condition_title}\n{'='*53}")

    #Reading the tab-separated results file into a pandas data table frame
    #sep ='\t' is used because DESeq2 result files are tab-delimited text files
    df = pd.read_csv(input_file, sep ='\t', na_values=["NA", ""])

    #Checking that the input file contains the required DESeq2 columns
    required_columns = {
        "gene_id", "baseMean", "log2FoldChange", "pvalue", "padj"
    }
    missing_columns = required_columns - set(df.columns)

    if missing_columns:
        raise ValueError(f"{input_file} is missing columns: {sorted(missing_columns)}"
                        )

    #Converting columns to numeric, turning 'NA' into NaN to fix string comparison errors during filtering
    numeric_cols = ['padj', 'pvalue', 'log2FoldChange', 'baseMean']
    for col in numeric_cols:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors='coerce')

    #Printing the total number of rows or genes found in this file for a quick data check
    #'df.shape[0]' is used because shape returns (rows, columns) and [0] gets the total row count (total genes)
    print(f" -> Total genes loaded: {df.shape[0]}")

    #Setting standard numerical limits used in biology to decide if a gene change is meaningful
    p_threshold = 0.05 #used to ensure the statistical result is real and not random
    lfc_threshold =1.0 #'fold change'is used to check if gene expression changed by at least two times(upregulated)
    
#Default all genes to "Not significant" before assigning up/down labels
    df['regulation'] = "Not significant"
    
    #Finding all upregulated genes :
    #Rows are filtered where the gene is statistically significant and show increased expression
    up_genes = df[
        (df['padj']< p_threshold)& #statistically real not a coincidence 
        (df['log2FoldChange'] > lfc_threshold) #expression has to be higher number
        ].copy()
    
    #Label filtered upregulated genes as 'Upregulated'
    up_genes['regulation'] = 'Upregulated'
    
    #Finding all downregulated genes :
    #Rows are filtered where gene is statistically significant but decreased expression
    down_genes = df[
        (df['padj']< p_threshold)& 
        (df['log2FoldChange'] < -lfc_threshold)#lower number in expression level
         ].copy()
    #Label filtered downregulated genes as 'Downregulated'
    down_genes['regulation'] = 'Downregulated'

    #Combining both upregulated and downregulated gene tables together into a single group
    sig_combined = pd.concat([up_genes, down_genes])

    #Calculating total number of genes that passed the significance filters
    total_significant = len(sig_combined)

    #Saving this new combined table into a separate tab-separated file for later use
    sig_combined.to_csv(output_file, sep= '\t', index = False) #not to save row numbers (0, 1, 2 etc.) as an extra column in the file

    #Open 'summary_report.txt' in write mode ('w') and assign it the temporary name 'summary_file'
    with open('summary_report.txt', 'a') as summary_file:
    
    #Write the condition title, total genes, and up/down regulated counts, then add a newline (\n)
       summary_file.write(
           f"[{condition_title}] Total: {len(df)} |"
           f"Significant DEGs: {total_significant}"
           f"(Upregulated: {len(up_genes)} |"
           f"Downregulated: {len(down_genes)})\n")
    
    #Generate the statistical summary table for fold changes, adjusted p-value and p-values, convert it to a string, and write it
       summary_file.write(f"\nStatistical Summary (log2FoldChange, p-value, adjusted p-value):\n")
       summary_file.write(str(df[['log2FoldChange', 'pvalue','padj']].describe()))
       summary_file.write("\n")
       
#============================================
# VOLCANO PLOT GENERATION
#============================================

  #Creating a new figure window with a specific width and height (8x6 inches) for the plot canvas
    plt.figure(figsize=(8,6))

  #Defining the statistical  p-value threshold limit(0.05 is standard for statistical significance)
    p_threshold = 0.05
  
  #Defining the biological log2 fold change threshold limit(1.0 means a 2-fold expression change)
    lfc_threshold = 1.0

  #Creating a boolean mask to filter and identify significantly upregulated genes(high fold change and significant p-value)
    signif_up = (df['log2FoldChange'] >= lfc_threshold) & (df['padj']< p_threshold)

  #Creating a boolean mask to filter and identify significantly downregulated genes(low fold change and significant p_value)
    signif_down = (df['log2FoldChange'] <= -lfc_threshold) & (df['padj']< p_threshold)

  #Creating a boolean mask for all non-significant genes(everything that is neither up or downregulated)
    non_signif = ~(signif_up | signif_down)

  #Plotting non-significant genes as gray scatter points with partial transparency(using alpha)
    plt.scatter(df.loc[non_signif, 'log2FoldChange'], -np.log10(df.loc[non_signif, 'padj'] + 1e-50),
            color = "lightgray",
            alpha =  0.6,
            label = "Not Significant")
  #Plotting upregulated genes as crimson(red) scatter points to highlight increased gene expression
    plt.scatter(df.loc[signif_up, "log2FoldChange"], -np.log10(df.loc[signif_up, "padj"] + 1e-50),
            color = "crimson",
            alpha = 0.8,
            label = "Upregulated")

  #Plotting downregulated genes as royalblue scatter points to highlight decreased gene expression
    plt.scatter(df.loc[signif_down, "log2FoldChange"], -np.log10(df.loc[signif_down, "padj"]+ 1e-50),
            color = "royalblue",
            alpha = 0.8,
            label = "Downregulated")

  #Drawing a vertical dashed line at the negative fold change threshold(-1.0)on the x-axis
    plt.axvline(-lfc_threshold, color = "black", linestyle = "--",linewidth = 1)

  #Drawing a vertical dashed line at he positive fold change threshold(+1.0) on the x-axis
    plt.axvline(lfc_threshold, color = "black", linestyle = "--", linewidth = 1)

  #Setting the label name for the horizontal x-axis representing fold changes
    plt.xlabel("Log2 Fold Change")

  #Setting the label name for the vertical y-axis representing statistical significance(-log10 p_value)
    plt.ylabel("-log10(adjusted p-value)")

  #Setting a dynamic title for the plot using the condition title variable
    plt.title(f"Volcano Plot : {condition_title}")

  #Displaying the plot legend box to identify the color groupings
    plt.legend()

  #Enabling a light background grid with 30% opacity to improve readability and structures
    plt.grid(True, alpha = 0.3)

  #Saving the generated volcano plot as a high-resolution PNG image 
    plt.savefig(f'{prefix}_volcano_plot.png', dpi = 300, bbox_inches = 'tight')

    plt.close()

#=============================================
# MA PLOT GENERATION
#=============================================

    fig, ax = plt.subplots(figsize =(6,5))

#Calculating log10-transformed mean normalized expression values(+1 handle zero counts safely) for the x-axis
    mean_expr = np.log10(df['baseMean'] + 1)

#Creating a boolean mask to isolate non-significant genes
    non_signif = ~(signif_up | signif_down)

#Plotting background non-significant genes in light gray with high transparency and small point size
    ax.scatter(mean_expr[non_signif], df.loc[non_signif, 'log2FoldChange'],
           c = "#CBD5E1", s = 6, alpha = 0.3, linewidths =0, zorder = 1)

#Ploting upregulated genes in teal (#0D9488)
    ax.scatter(mean_expr[signif_up], df.loc[signif_up, 'log2FoldChange'],
               c="#A78BFA", s=10, alpha=0.8, linewidths=0, zorder=2, label="Upregulated")

#Plotting downregulated genes
    ax.scatter(mean_expr[signif_down], df.loc[signif_down, 'log2FoldChange'],
               c="#EA580C", s=10, alpha=0.8, linewidths=0, zorder=2, label="Downregulated")

#Drawing a horizontal reference line at y=0 representing zero differential expression
    ax.axhline(0, color = "#1E3A5F", lw = 0.8, zorder = 3)

#Set axis labels using clean LaTeX formatting and bold font styling
    ax.set_xlabel(r"$\log_{10}(\text{baseMean}+1)$", fontsize = 11, fontweight  ="bold")
    ax.set_ylabel(r"$\log_2$ Fold Change ", fontsize = 11, fontweight = "bold")
    ax.set_title(f"MA PLOT : {condition_title}", fontsize = 12, fontweight = "bold")

#Hide top and right enclosing borders for aesthetic
    ax.spines[["top","right"]].set_visible(False)

    plt.tight_layout()
    plt.savefig(f"{prefix}_ma_plot.png", dpi = 300)
    plt.close()

#====================================================
# P-VALUE HISTOGRAM GENERATION
#===================================================

#Creating a new figure window with a specific width and height for the distribution
    plt.figure(figsize=(6, 4))

#Plotting a histogram of the p-values column from the dataframe with 30 bins
    plt.hist(df['pvalue'].dropna(), bins = 30, color = '#2563EB', edgecolor ='black', alpha = 0.7)

#Setting the label name for the horizontal x-axis representing the statistical p-values
    plt.xlabel("p-value", fontsize = 11, fontweight = "bold")

#Setting the label name for the vertical y-axis representing the frequency or count of genes
    plt.ylabel("Frequency", fontsize = 11, fontweight = "bold")

#Setting a title using the condition title variable
    plt.title(f"P-value Distribution : {condition_title}", fontsize = 12, fontweight = "bold")

#Disabling the top and right enclosing borders of the plot axes for a cleaner aesthetic look
    plt.gca().spines[["top", "right"]].set_visible(False)

#Automatically adjusting plot layout parameters to prevent label clipping
    plt.tight_layout()

#Saving the generated p-value histogram as a PNG image file with 300 DPI
    plt.savefig(f"{prefix}_pvalue_histogram.png", dpi = 300, bbox_inches = 'tight')

#Closing the current matplotlib figure window to free up resources
    plt.close()

#=====================================================
# HEATMAP GENERATION FOR TOP DEGs
#=====================================================
   #Break ties by raw p-value if available, otherwise sort by ajusted p-value alone
    sort_cols = ["padj", "pvalue"] if "pvalue" in sig_combined.columns else ["padj"]
    subset_cols = list(dict.fromkeys(sort_cols + ["log2FoldChange", "gene_id"]))
    
    #Check whether any genes passed the significance thresholds
    if sig_combined.empty:
        #Display a mesaage instead of trying a plot an empty dataset
        ax.text(0.5, 0.5 , "No significant genes found", ha ="center", va ="center", )
        ax.set_axis_off()
        fig.tight_layout()
        fig.savefig(f"{prefix}_heatmap_top20.png", dpi=300, bbox_inches="tight")
        plt.close(fig)

    else:
        #Break ties by raw p-value if available, otherwise sort by ajusted p-value alone
        sort_cols = ["padj", "pvalue"] if "pvalue" in sig_combined.columns else ["padj"]
        
       #Drop rows missing padj or log2FoldChange, rank most significant first, cap at top 20, and index by gene_id
        top_heatmap_df = (
            sig_combined.sort_values("padj")
            .head(20)
            .set_index("gene_id")
        )

    #Guard against the case where significant genes existed but all had NaN padj/log2FoldChange values
    if top_heatmap_df.empty:
        #Create a compact figure for the fallback message
        fig, ax = plt.subplots(figsize=(6, 4))
        #Inform the user that no valid numeric rows were available to plot
        ax.text(0.5, 0.5, "No valid significant genes to plot", ha="center", va="center", fontsize=11)
        #Hide axes for clean presentation
        ax.set_axis_off()
        fig.tight_layout()
        fig.savefig(f"{prefix}_heatmap_top20.png", dpi=300, bbox_inches="tight")
        plt.close(fig)
    else:
        #Extract the log2FoldChange column as a DataFrame so Seaborn retains row and column labels
        heatmap_data = top_heatmap_df[["log2FoldChange"]]
        #Scale figure height dynamically so small DEG sets (e.g., < 20 genes) don't look stretched
        fig_height = max(4.0, 0.38 * len(heatmap_data) + 2.0)
        #Create the figure and axes matched to the number of genes plotted
        fig, ax = plt.subplots(figsize=(6, fig_height))


    #Generating a Seaborn heatmap to visualize the log2 fold change patterns
    sns.heatmap(heatmap_data, annot = True, fmt = ".2f", cmap = "vlag", center = 0, cbar_kws ={'label':'Log2 Fold Change'},linewidth = 0.5, ax = ax, )
    
    ax.set_ylabel("Gene ID")

    #Setting a title for the heatmap plot usung the condition title variable
    ax.set_title(f"Heatmap of Top 20 Significant DEGs\n{condition_title}", fontsize = 11, fontweight = "bold")

    fig.tight_layout()
    
    #Saving the generated heatmap as a PNG image
    fig.savefig(f'{prefix}_heatmap_top20.png', dpi = 300, bbox_inches ='tight')

    #Closing the current figure window
    plt.close(fig)

    #Return data tables so they are stored in variables for future plotting steps
    return df, up_genes, down_genes

#Tested and verified working with separate script and input directories:
# python3 ~/bioinfo_lesson/script_DESeq2_1.py --input_dir ~/LIFE4138_2627/LIFE4138_2627.my-fork/LIFE4138_PYTHON_coursework/input
#Confirmed that the pipeline reads the .tsv files and generates all output files/plots as expected.

if __name__ == "__main__":
    #Setting up command-line argument parser to allow dynamic folder path input 
    parser = argparse.ArgumentParser(description = "Automated DESeq2 Analysis Pipeline")
    parser.add_argument(
        "--input_dir",
        type=str,
        default="input",
        help= "Path to the directory containing input TSV result files"
    )

    #Ignores the kernel arguments by Jupyter Notebook
    args, unknown = parser.parse_known_args()

    #Convert the argument string into a Path object
    input_dir = Path(args.input_dir)

    #Find all TSV input files in the specified folder
    input_files = sorted(input_dir.glob("*.tsv"))

    #If no files are found, raise a message
    if not input_files:
        raise FileNotFoundError(f"No.tsv files found in {input_dir.resolve()}")

    #Initialize or reset the summary report text file at the start of execution
    with open('summary_report.txt', 'w') as summary_file:
        summary_file.write("DESeq2 Automated Pipeline Summary Report\n" + "="*45 + "\n\n")

    #Loop through each detected input file automatically, allowing different datasets to be processed without code changes
    for file_path in input_files:
        file_name = file_path.name
        prefix = file_name.split('.')[0] #extracts prefix
        condition_title = f"Condition Comparison: {prefix}"
        output_file = f"{prefix}_significant_genes.tsv"

        #Execute the comprehensive DESeq2 analysis function for the current file
        analyze_deseq2(
            input_file = file_path,
            condition_title = condition_title,
            output_file = output_file,
            prefix = prefix
        )

    print("\nAll datasets, plots and summary tables have been generated succesfully!")