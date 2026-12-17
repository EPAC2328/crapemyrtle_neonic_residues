# README
## Article Information
This is a folder containing raw data, analysis files, and outputs used for this manuscript
### **Neonicotinoid insecticides in crapemyrtle pollen following treatment for crapemyrtle bark scale (Hemiptera: Eriococcidae) create hazards for flower-visiting insects** 
### Augusta Kilburn, David W. Held, Christopher M. Ranger, Amanda R. Vinson, Elijah P. Carroll
Contact, David Held: dwh0004@auburn.edu; Elijah Carroll: epc0015@auburn.edu

The paper is published in [Pest Management Science](insert DOI).  

  This project consists of three datasets and one analysis, along with raw data presented in a table and a figure. The analyzed data consists of a community dataset of floral visitors collected through sweep netting. This data was used to compare abundance and community compositions of crape myrtle floral visitors along a rural to urban gradient. The two other datasets are from experiments that recovered and quanitfied neonicotinoid concentrations (imidacloprid and dinotefuran) from leaf and floral tissues from uninfested, landscape established crape myrtle trees at different timings post-treatment across two years.  

## Table of contents 
- README.md - this file
- analysis
    - Floral_visitors.R - Used to conduct analysis to test for differences in abundance and community composition of crape myrtle floral visitors along a rural to urban gradient
    - Residue.R: Used to generate outputs of leaf and floral concentrations of neonicotinoids in crape myrtle tissues at different timings post-application. 
- data: All raw datasets used for analysis and generating outputs
    - bloom_intensity.csv - Data on double-blind blooom intensity ratings of trees used for the floral visitation survey (ratings from Amanda Vinson and Elijah carroll). This was used to conduct an analysis to determine whether significant variation in bloom intensity occurred between trees along the rural to urban gradient
    - Leaf_res.csv: Neonicotinoid concentrations in leaf tissues used for generating figures/tables 
    - Pollen_res.csv: Neonicotinoid concentrations in pollen tissues used for generating figures/tables
    - Sweep_survey.csv: Data on insect families and abundances of insect floral visitors to crape myrtle
        - columns in this dataset
            - Site - Sites in Auburn/Opelika AL where trees are located
            - tree - three trees used per site
            - urban - Level of urbanization (three categories; R = rural, S = suburban; U = urban)
            - abd - total abundance of floral visitors on each tree
    - Weather_metadata_NCEI.csv - Weather data for each day when surveys on floral visitation were conducted
- output: Generated graph outputs from r
    - Abundance.pdf - Graph depicting the abundance of crape myrtle insect floral visitors along a rural to urban gradient
    - Abundance.png - same as above, different .ext
    - NMDS ordination.png - non-metric multidimensional scaling ordination used to vizualize differences in floral visiting insect communities of crape myrtle along a rural-to-urban gradient. 
    - residue_panel.pdf - Graph panel depicting a box and whiker plot of the concentrations of neonicotinoid residues in crape myrtle pollen and leaf tissues at different seasonal timings post-applicaiton in years 1 and 2 post-application
    - residue_panel.png - Same as above, different .ext
    - residue_panel.svg - inkscape graphical editor file used to reformat residue graph panel that was generated from r. 