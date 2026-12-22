// Unpack a downloaded zip into outdir/<subdir>, flattening any folders inside it (Python zipfile: no unzip needed).
process UNZIP_FLAT {
    tag "${zip.name}"
    label 'process_single'
    // subdir '' = intermediate only (e.g. MAGMA's hg19 g1000 before it is split, lifted and sorted): saveAs runs per
    // file with the task's inputs in scope and returning null skips publishing (enabled: can't see task inputs)
    publishDir "${params.outdir}/${subdir}", mode: params.publish_dir_mode, saveAs: { fn -> subdir ? fn.tokenize('/')[-1] : null }

    input:
        tuple val(key), val(subdir), path(zip)

    output:
        tuple val(key), path('out/*'), emit: files

    script:
        """
        python3 - <<'PY'
import os, shutil, zipfile
os.makedirs('out', exist_ok=True)
with zipfile.ZipFile('${zip}') as z:
    for info in z.infolist():
        name = os.path.basename(info.filename)
        if name and not info.is_dir():
            # stream in 16 MB chunks: genotype files can be larger than the task's memory
            with z.open(info) as src, open(os.path.join('out', name), 'wb') as dst:
                shutil.copyfileobj(src, dst, 16 << 20)
print(sorted(os.listdir('out')))
PY
        """

    stub:
        """
        mkdir -p out && touch out/stub.bed out/stub.bim out/stub.fam
        """
}
