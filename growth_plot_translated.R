#!/usr/bin/env Rscript

#Description of code function: Read and validate growth measurements, summarize length by group and time, plot individual growth and group means with SEM error bars, and save the plot.

#Suggested Improvements: Check that required columns exist,handle missing measurements, use correct summary statistics, and call main() so the script runs when executed


#Load the tidyverse package(includes 'readr','dplyr','ggplot2') for data manipulation and plotting
library(tidyverse)

#set the input data file
INPUT_CSV <- "growth_data.csv"

#set the output plot file
OUTPUT_PNG <- "growth_plot.png"

#Specify the groups and their plotting order
GROUP_ORDER <- c("Control", "Pesticide")

#Assign a color to each group
COLOURS <-c("Control"="steelblue","Pesticide"="darkorange")

#Assign the plot size and image resolution
FIGURE_SIZE <- c(11, 7)
DPI <- 300

#Choose whether to show individual growth lines
SHOW_INDIVIDUALS <- TRUE
#Make individual lines faint
INDIVIDUAL_ALPHA <- 0.15

#Assign the size of the caps on the SEM error bars
ERROR_BAR_CAPSIZE <- 5

#Read the input file and check its contents
load_data <- function(filename){

    #Read the CSV file
    df <- read.csv(filename)

    #List the columns needed by the analysis with creating a character vector
    required_columns <- c("group", "individual", "time", "length")

    #Find any required columns missing from the file; added ! to select required columns that are missing before error
    missing <- required_columns[!required_columns %in% names(df)]

    #Stop with a specific message if a required column is missing
    #Initially written simply as 'if (missing)', but updated to 'length(missing) > 0' 
    #because R throws an error on direct vector evaluation and requires an explicit length check.
    if (length(missing)>0){
        stop(paste("Missing required columns:", paste(missing, collapse = ",")))
    }

    #Pipe data frame through mutate to enforce numeric data types and arrange rows in logical order
    df <- df%>%
     mutate(
        time = as.numeric(time),
        length = as.numeric(length)
    )%>%
    arrange(group, individual, time)

    #Return the checked and sorted data frame to the rest of the script
    return (df)
}

#Define a custom function to compute group-level descriptive statistics across time points
calculate_summary <-function(df){
     summary_df <- df%>%
      group_by(group, time)%>% 
      #Summarize measurements for each group at each time
        summarise(
            mean=mean(length, na.rm=TRUE), #Calculate the average length
            sd= sd(length, na.rm=TRUE), #Calculate the standard deviation
            n=n(), #Count the total number of observations (sample size) for each group and time point
            .groups = "drop" #equavalent of 'reset_index()' 
        )%>%
#Calculate the standard error of the mean (SEM) for each group and time point.
#SEM is the standard deviation divided by the square root of the sample size
       mutate(sem = sd / sqrt(n))
    
#Return the summary table, including the new SEM column.
    return (summary_df)
}

# Define a custom function to build, style, and save the multi-layered ggplot visualization
plot_growth <- function(df, summary_data)  {
    
    #Doesn't need to initialize a figure or axes object beforehand
    #Start an empty ggplot so each data layer can use its own data frame
    growth_plot <- ggplot() #changed 'ggplot2' into 'ggplot()'

    
    for (group in GROUP_ORDER)  {

        #Filter the raw dataset to extract individual time-series records belonging exclusively to the current group; 
        #'.env$group' instead of '!!group' to avoid environment scoping issues and prevent dplyr from confusing the external loop variable with data frame columns
        group_df <- df%>%filter(group == .env$group)

        #Filter the pre-calculated summary statistics for the current group and sort records chronologically by time
        group_summary <- summary_data %>% filter(group == .env$group)%>% arrange(time)
      
        #Print a warning message and skip to the next iteration if the group contains zero records
        if (nrow(group_df) == 0)  { #Fixed missing parentheses around the condition
            message("Warning: No data for group '", group, "'")
            next
        }
        #Look up the color mapped to the current group, defaulting to grey if missing
        colour <- COLOURS[group]
        if(is.na(colour)){
            colour <- "grey"
        }

        #Check if individual trajectory lines are enabled via configuration
        if (SHOW_INDIVIDUALS) {

            #Add individual trajectory lines (ggplot automatically groups by 'individual' here)
            growth_plot <- growth_plot + geom_line(
              data = group_df,
              aes(x = time, y = length, group = individual),
              color=colour,
              alpha=INDIVIDUAL_ALPHA,
              linewidth= 1
             )
        }      
        #Add SEM error bars to the plot for each summary data point
        growth_plot<- growth_plot + 
            geom_errorbar(
                data = group_summary,
                #specify the summarized data frame
                #Map time to the x-axis and define the vertical error span from 'mean-sem' to 'mean+sem'
                aes(x = time, ymin = mean-sem, ymax = mean+sem, color = group),
                color=colour,
                #Python-specific 'capthick' and 'elinewidth' were removed because R uses a single linewidth parameter
                linewidth=1.5,
               #Python's 'markersize' and 'zorder' were removed as they are matplotlib-specific and invalid in ggplot2
                width = 0.2 #sets the horizontal cap size at the ends of the error bars    
              ) +
              #Trend line connecting group mean values across time points('-' in fmt="o-" in python)
              geom_line(
                  data = group_summary,
                  aes(x = time, y = mean),
                  color = colour,
                  linewidth = 2.5
              ) +
              #Point makers showing the exact group mean at each time point('o' in fmt="o-" in python)
              geom_point(
                  data = group_summary,
                  aes(x = time, y = mean),
                  color = colour,
                  size = 5
              ) 
         } #End of 'for' loop
    
#Add main title, axis labels, grid customization, and theme settings
#'labs()' and 'theme()' replace matplotlib's separate ax.set_title(), ax.set_grid(), etc
growth_plot <- growth_plot +
labs(title = "Growth: Control vs Pesticide", x = "Time(days)", y = "Length(mm)") +
theme_minimal()+
    theme(
        plot.title = element_text(size = 16, face = "bold"),
        axis.title = element_text(size = 13),
        panel.grid.major =element_line(linewidth = 0.25), #'element_text' is changed to 'element_line' for grid lines
        legend.text = element_text(size = 12),            # 'size' removed and instead 'linewidth' added 
    ) 
#'plt.tight_layout()' was removed because ggsave() and ggplot2 automatically handle spacing and layout formatting.
ggsave(
    filename = OUTPUT_PNG,
    plot = growth_plot,
    width = FIGURE_SIZE[1],
    height = FIGURE_SIZE[2],
    dpi = DPI,
    bg = "white"
  )
    #Display the final plot
    print(growth_plot)
  }

    #Run the complete analysis from loading the data to making the plot
    main<- function(){

    #Load and check the input data before using it
    df <- load_data(INPUT_CSV)
    #Report how many measurements were read
    cat("Loaded",nrow(df), "measurements\n")

    #Show the number of measurements in each group.
    cat("\nGroups:\n")
    print(table(df$group)) #'table()' replaces Python's 'value_counts()' method

    #Calculate and display the group/time summary table
    summary_table<- calculate_summary(df)
    cat("\nSummary statistics:\n")
    print(summary_table)
        
    #Call plot_growth function to generate and save the chart
    plot_growth(df, summary_table)
    #Confirm the name of the saved plot file
    cat(sprintf("\nFigure saved to: %s\n",OUTPUT_PNG))
}
#Call main() so the analysis runs when this R script is executed.
main()