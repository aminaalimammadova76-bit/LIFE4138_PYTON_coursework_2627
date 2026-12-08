#!/usr/bin/env python3

"""
Description of code function: 
Reads growth data,calculates mean legth and SEM for each group at each time
plots individual growth trajectories and group summaries, and saves as a PNG plot.

Suggested Improvements: 
Check that required columns exist,handle missing measurements, 
use correct summary statistics, and call main() so the script runs when executed

"""
#NumPy is used to calculate the square root in the SEM formula
import numpy as np

#Pandas reads and summarizes the CSV data
import pandas as pd

#Matplotlib creates and saves the plot
import matplotlib.pyplot as plt


#Name of the input data file
INPUT_CSV = "growth_data.csv"

#Name of the output plot file
OUTPUT_PNG = "growth_plot.png"

#Groups to plot, in the desired order
GROUP_ORDER = ["Control", "Pesticide"]

#Assign a color to each group
COLOURS = {
    "Control": "tab:blue",
    "Pesticide": "tab:orange"
}

#Set the plot size and image resolution
FIGURE_SIZE = (11, 7)
DPI = 300

#Choose whether to show each individual's growth line
SHOW_INDIVIDUALS = True

#Make individual lines faint so the group summaries are easy to see
INDIVIDUAL_ALPHA = 0.15

#Set the size of the caps on the SEM error bars
ERROR_BAR_CAPSIZE = 5

#Read the CSV file and check that required columns are present
def load_data(filename):

    #Load the CSV data into a pandas DataFrame
    df = pd.read_csv(filename)

    #List the columns needed by the rest of the script
    required_columns = {
        "group",
        "individual",
        "time",
        "length"
    }

    #Find any required columns missing from the file
    missing = required_columns - set(df.columns)
    
    # Stop with a specific message if required columns are absent
    if missing:
        raise ValueError(
            f"Missing required columns: {missing}"
        )

    #Convert time and length to numeric values; raise an error if conversion fails
    df["time"] = pd.to_numeric(df["time"], errors="raise")
    df["length"] = pd.to_numeric(df["length"], errors="raise")

    #Sort observations so each individual's measurements are in time order
    df = df.sort_values(
        ["group", "individual", "time"]
    )

    #Return the checked and sorted data
    return df


#Calculate mean length, standard deviation, sample size, and SEM.
def calculate_summary(df):

    #Group measurements by group and time, then calculate summary statistics
    summary = (
        df.groupby(["group", "time"])
        .agg(

            #ERROR 1(SILENT): "growth" is not a data column; summarize "length"
            #and aggregarion function from "median" to "mean" to match the plot label 
            mean=("length", "mean"),
            sd=("length", "std"),
            n=("length", "count")
        )
        .reset_index()
    )

    #ERROR 2(SILENT): SEM is standard deviation divided by the square root of n
    summary["sem"] = (
        summary["sd"] / np.sqrt(summary["n"])
    )

    #Return the summary table
    return summary

#Plot individual measurements and group means with SEM error bars
def plot_growth(df, summary):

    #Create the figure and axes used for the plot.
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)

    #Plot each group separately using its assigned color
    for group in GROUP_ORDER:

        #Select the raw measurements for this group
        group_df = df[df["group"] == group]

        #Select this group's summary and sort it by time.
        group_summary = summary[
            summary["group"] == group
        ].sort_values("time")

        #Warn and skip the group if there are no measurements for it
        if group_df.empty:
            print(f"Warning: No data for group '{group}'")
            continue
            
        #Get the color assigned to this group
        colour = COLOURS.get(group, "grey")

        #Optionally draw one faint line for each individual
        if SHOW_INDIVIDUALS:

            for individual, individual_df in group_df.groupby(
                "individual"
            ):

                ax.plot(
                    individual_df["time"],
                    individual_df["length"],
                    color=colour,
                    alpha=INDIVIDUAL_ALPHA,
                    linewidth=1
                )
                
        #Draw the group mean and SEM at each time point
        ax.errorbar(
            group_summary["time"],
            group_summary["mean"],
            #ERROR 3(LOUD): Matplotlib expects the error-bar argument to be named yerr
            #Initially tried 'xerr', but updated to 'yerr' after verifying 
            #that the calculated SEM corresponds to 'length' values on the Y-axis'''
            
            # yerr is used because SEM calculates the error for 'length' (Y-axis), 
            # not 'time' (X-axis). Matplotlib requires 'yerr' for vertical error bars.
            yerr=group_summary["sem"],
            fmt="o-",
            color=colour,
            linewidth=2.5,
            markersize=5,
            capsize=ERROR_BAR_CAPSIZE,
            capthick=1.5,
            elinewidth=1.5,
            label=f"{group} (mean ± SEM)",
            zorder=10
        )

    #Add a title and descriptive axis labels
    ax.set_title(
        "Growth: Control vs Pesticide",
        fontsize=16
    )

    ax.set_xlabel("Time (days)", fontsize=13)
    ax.set_ylabel("Length (mm)", fontsize=13)

    #Add a light grid to make values easier to read
    ax.grid(True, alpha=0.25)

    #Display the legend identifying the groups
    ax.legend(fontsize=12)

    #Adjust the layout so labels fit in the figure
    plt.tight_layout()
    
    #Save the plot as a high-resolution PNG image
    plt.savefig(
        OUTPUT_PNG,
        dpi=DPI,
        bbox_inches="tight"
    )

    #Display the plot
    plt.show()

#Run the data loading, summary, and plotting steps
def main(): 

    #Load and check the input data.
    df = load_data(INPUT_CSV)


    #Report how many measurements were loaded
    print(f"Loaded {len(df)} measurements")

    #Display the number of measurements in each group.
    print("\nGroups:")
    print(df["group"].value_counts())

    #Calculate and display the summary statistics
    summary = calculate_summary(df)

    print("\nSummary statistics:")
    print(summary)
    
    #Create and save the growth plot
    plot_growth(df, summary)
    
    #Tell the user the output filename
    print(f"\nFigure saved to: {OUTPUT_PNG}")

#ERROR 4(LOUD): call main() when this file is run as a script
#(prevents auto-executon on import)

#Firstly tried running without calling main(), but got no output/results. 
#Realized the main() function must be invoked to execute the script.
if __name__ == "__main__":
    main()