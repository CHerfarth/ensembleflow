### GUIDE TO USING THE PIPELINE


## RUNNING ON IBEX/ HPC
- Use SLURM script to submit your Nextflow run command.


## RUNNING A PIPELINE 
For memory efficiency: 
- Use Nextflow clean -f after each run so that Necxtflow clears unneeded cache 
- Use -resume where possible 


## RESUMING A SESSION 
- use Nextflow's command to clear unnecessary work files 
    - Nextflow knows what to keep such that it will resume properly.
- The working logic of the resume workflow:
    - The crucial point here is stable hashing across modules. The hashing is passed on accurately from the initial identity (id) given 
    at systems_set up module when splitting the csv rows. Thus, in between runs, the row number of the complex must be consistent for proper resuming. Adding a new complex at the end of the csv is safe. 

## AFTER RUNNING THE PIPELINE 
- Clear work dir if not required, results would suffice.

## NEXTFLOW LOGS
- To see the runs: nextflow run
- To see the status of the processes for that run: nextflow log <run_name> -f 'process,status,hash' 

## STORAGE CHECKS 
- To see the work folders space occupation, sorted: du -sh /ibex/user/civekfk/mdflow2/work/* | sort -rh 