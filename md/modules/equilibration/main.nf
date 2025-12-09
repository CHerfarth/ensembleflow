

process equilibrate_systems {
    input:
        path pdb_file
    output: 
        path "equilibrated/*.pdb"
    
    script:
        """
        mkdir -p equilibrated
        python3 ${moduleDir}/resources/equilibrate.py --input_pdb ${pdb_file} --output_dir equilibrated
        """
}