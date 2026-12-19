// Unpack a downloaded zip into outdir/<subdir>, flattening any folders inside it (Python zipfile: no unzip needed).
process UNZIP_FLAT {
    tag "${zip.name}"
    label 'process_single'
    publishDir "${params.outdir}/${subdir}", mode: params.publish_dir_mode, saveAs: { it.tokenize('/')[-1] }

    input:
        tuple val(key), val(subdir), path(zip)

    output:
        tuple val(key), path('out/*'), emit: files

    script:
        """
        python3 - <<'PY'
import os, zipfile
os.makedirs('out', exist_ok=True)
with zipfile.ZipFile('${zip}') as z:
    for info in z.infolist():
        name = os.path.basename(info.filename)
        if name and not info.is_dir():
            with open(os.path.join('out', name), 'wb') as fh:
                fh.write(z.read(info))
print(sorted(os.listdir('out')))
PY
        """

    stub:
        """
        mkdir -p out && touch out/stub.bed out/stub.bim out/stub.fam
        """
}
