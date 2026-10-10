ISSUES WITH THE CURRENT PIPELINE
- occupies storage super fast  -> why? 
for one complex -> after each trajectory being saved 



what could be improved 

easy fix - what's saved 
- system set up: just output the minimzed pdb and chk

DEBUGGING 
1) start w running clemen's laatest pipeline with quick params 
the output structure was 
/results/system/
-checkpoints
-logs
-pdbs
-stats
-system_data
-trajectories
TOTAL STORAGE (du -sh *) -> 6.6G
(base) [civekfk@vsc509-03-l work]$ du -sh *  
545M    18
558M    43
1.1G    56
48K     6c
558M    6d
558M    80
558M    85
404K    88
558M    8a
558M    95
44K     b1
1.7G    ba
95M     f3

next- trying to fix the directories issue 
--> 6.7G (didn't rly fix it)



PICK UP FROM TRYING TO FIX THIS- WHY'D IT HAPPEN

after removing duplicates -> 4.7G + ENSURING TRANSFER OF PKL (required for equilibration) -> 6.3G now

- nf didnt log the fail in productionn (need to dig into to production)

-> after major fixes: results file 1.1G

###PROBLEMS HERE
- the pipeline is such that each traj has its own copy after minimization (duplicates) but act the same og file goes to equilibration so we don't really need these duplicates (one is enough) -> changes in orchestrator and python code 
    - equilibration doesnt know to repeat n times, it just performs on the already existing duplicate files -> NOT efficient 
    - FIX: in system set up changed the create system files to not copy the entire thing but make empty dirs
        - in equilibration's main: pass the traj dirs for output 

- RESUME doesn't resume properly 
- Publish per complex 

<<<<<<< HEAD
- The id used for the complex is dependent on the order of the complex in the csv, it uses the position rather than the complex name as an identifier which is a weakness. meta.id that uses the name of the complex would be a stronger approach. 
=======
- The id used for the complex is dependent on the order of the complex in the csv, it uses the position rather than the complex name as an identifier which is a weakness. meta.id that uses the name of the complex would be a stronger approach. 
>>>>>>> kevsercivek/main
