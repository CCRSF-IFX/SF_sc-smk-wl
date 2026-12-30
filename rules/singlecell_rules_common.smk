import os
pipeline_name = getattr(config, "pipeline", "rna").lower()

def get_flag4report(wildcards):
    flag = ""
    if pipeline_name == "pipseq": 
        img_abs_path = os.path.join(os.getcwd(), "workflow/images/SingleCell_RNA_PIPseq.png")
        flag = flag + f" -w {img_abs_path}"
    if pipeline_name == "fixedrna":
        multiplex = getattr(config, "multiplex", False) 
        if multiplex:
            flag = flag + f" --multiplex {config.multiplex}"
    return flag 

testing = getattr(config, "test_email", False)
args4wreport_test = "--test" if testing else ""
yields = getattr(config, "yields", False)
args4wreport_yields = f"--yields {yields}" if yields else ""

software = "Cellranger"
if pipeline_name == "pipseq":
    software = "PIPseeker"
elif pipeline_name in ("bdrhapsody", "bd_rhapsody"):
    software = "BDRhapsody"
elif pipeline_name == "pixiome":
    software = "Pixelator"
elif pipeline_name == "trekker":
    software = "Trekker"

# rule prep_fastq_folder:
#     params:
#         fastq_path = prep_fastq_folder_ln
#     output:
#         log="fastq/Sample_{sample}.log"
#     shell:
#         """
#         ls {params.fastq_path}/*.fastq.gz > {output.log}
#         """

def output_list_web_summary(wildcards):
    """Get the list of web summary from cellranger count or cellranger multi"""
    if pipeline_name == "pipseq":
        return expand("{sample}/barcodes/barcode_whitelist.txt", sample=samples)
    elif pipeline_name == "multi":
        return expand("{sample}/outs/per_sample_outs/{sample}/web_summary.html", sample=samples)
    else:
        return expand("{sample}/outs/web_summary.html", sample=samples)

if pipeline_name in ("pipseq", "nopipe", "parsebio", "bdrhapsody", "bd_rhapsody", "pixiome"):
    aggregate = False

active_script_folder = ""
if hasattr(program, "active_scripts"):
    active_script_folder = program.active_scripts

if external == False:
    if testing:
        rule copy:
            input: xreport_result, wreport_result#, expand("finalreport/{sample}.html", sample=samples)
            output: touch('copy.complete')
            log: copy_result
            shell: "mkdir -p {program.copydir}/pipeline_testing/{run_name}/{project_name}; cp -r finalreport {program.copydir}/pipeline_testing/{run_name}/{project_name} >> {log}; cd {one_up}; cp -v *.docx {program.copydir}/pipeline_testing/{run_name}/{project_name} >> {log}; cp -v *.xlsx {program.copydir}/pipeline_testing/{run_name}/{project_name} >> {log}"
    else:
        rule copy:
            input: xreport_result, wreport_result#, expand("finalreport/{sample}.html", sample=samples)
            output: touch('copy.complete')
            log: copy_result
            shell: "mkdir -p {program.copydir}/{run_name}/{project_name}; cp -r finalreport {program.copydir}/{run_name}/{project_name} >> {log}; cd {one_up}; cp -v *.docx {program.copydir}/{run_name}/{project_name} >> {log}; cp -v *.xlsx {program.copydir}/{run_name}/{project_name} >> {log}"
    meta2json_script_path = os.path.join(analysis, "scripts/SF_scDMEarchive/cli/meta2json_single_cell.py")
    if aggregate:
        rule archive:
            input: metadata = report_result, aggr_log = "run_10x_aggregate.log", fastq_manifest = FASTQ_MANIFEST_PATH
            output: touch('archive_setup.complete')
            params: fastqs = ",".join([os.path.dirname(name.rstrip('/')) for name in flowcells.values()]), runs = ','.join([j for i in flowcells for j in run_names if i in j])
            log: "archive.log"
            shell: "cd {one_up}; python {meta2json_script_path} --pipeline {config.pipeline} -m {input.metadata} -r {params.runs} -f {params.fastqs} --fastq-manifest {config.analysis}/{input.fastq_manifest} -c {config.analysis} -a {config.analysis}/AggregatedDatasets > {log}"
    else:   ## aggregate is false
        rule archive:
            input:
                metadata = report_result,
                summaryFiles = [] if pipeline_name == "nopipe" else "finalreport/metric_summary.xlsx",
                fastq_manifest = FASTQ_MANIFEST_PATH
            output: touch('archive_setup.complete')
            params: fastqs = ",".join([os.path.dirname(name.rstrip('/')) for name in flowcells.values()]), runs = ','.join([j for i in flowcells for j in run_names if i in j])
            log: "archive.log"
            shell: "cd {one_up}; python {meta2json_script_path} --pipeline {config.pipeline} -m {input.metadata} -r {params.runs} -f {params.fastqs} --fastq-manifest {config.analysis}/{input.fastq_manifest} -c {config.analysis} > {log}"

    rule report:
        output: 
            report_result
        shell: 
            """
cd {one_up}; perl {active_script_folder}/run_GenerateAllReports.pl -flowcell {flowcell} -p {csas} -s 2 -u {unaligned} -f {run_name} -t 0 -m 1 -e 2 -r 1 -x verajc:test1test2 -software {software} ; rm -f {xreport_result}
"""

    rule xreport:
        input: report_result, metric = "finalreport/metric_summary.xlsx"
        output: xreport_result
        shell: "cp {input.metric} {xreport_result}"

    rule wreport:
        input: 
            metadata = report_result, 
            excel = "finalreport/metric_summary.xlsx",
            pixiome_summary = ["finalreport/summaries/experiment-summary.html"] if config.pipeline == "pixiome" else []
        output: 
            wreport_result
        params: 
            runs = ','.join(run_names), 
            pipeline = config.pipeline + "_TCR" if getattr(config, "tcr", False) else config.pipeline,
            workflow_flag = get_flag4report,
        shell: 
            """
        cd {one_up}; \
        python {analysis}/scripts/SF_scWordReport/run_wordreport_sc.py \
               --pipeline-id {pipeline_id} -e {analysis}/{input.excel} -m {input.metadata} \
               -c {current_cellranger} -p {params.pipeline} -r {params.runs} \
               {params.workflow_flag} {args4wreport_test} {args4wreport_yields}
"""
    if testing: 
        onsuccess:
            success = "Yes"
            al = analysis
            shell(r'''python {analysis}/workflow/scripts/sendmail4test.py {success} {al} {testing} > snakemake.stats''')
    
        onerror:
            success = "No"
            al = analysis
            shell(r'''python {analysis}/workflow/scripts/sendmail4test.py {success} {al} {testing}''')
    else:
        onsuccess:
            success = "Yes"
            al = analysis
            shell(r'''python {analysis}/workflow/scripts/sendmail.py {success} {al} > snakemake.stats''')
    
        onerror:
            success = "No"
            al = analysis
            shell(r'''python {analysis}/workflow/scripts/sendmail.py {success} {al}''') 
