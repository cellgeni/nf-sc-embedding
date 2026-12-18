/*
 * Module: cellgeni/irods/getfile
 */

process IRODS_GETFILE {
    tag "${meta.id}"

    input:
    tuple val(meta), val(irodsfile)

    output:
    tuple val(meta), path("${irodsfile.tokenize('/')[-1]}"), emit: file
    path 'versions.yml'                                    , emit: versions

    script:
    def args =task.ext.args ?: '-f -v -K -X restartfile.txt --retries 5'
    """
    # check if the file exists on iRODS and note a collection
    if ils ${irodsfile} 2>&1 | grep -q 'No such file or collection' ; then
        echo "File ${irodsfile} does not exist on iRODS"
        exit 1
    fi

    # get the file from iRODS
    iget ${args} ${irodsfile}

    # calculate the md5 checksum of the downloaded file
    localmd5=\$(md5sum ${irodsfile.tokenize('/')[-1]} | awk '{print \$1}')
    irodsmd5=\$(ichksum "${irodsfile}" | awk '{print \$NF}')

    # compare the checksums
    if [ "\$localmd5" != "\$irodsmd5" ]; then
        echo "MD5 checksum mismatch for ${irodsfile}"
        echo "Local MD5: \$localmd5"
        echo "iRODS MD5: \$irodsmd5"
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        irods: \$(ienv | grep version | awk '{ print \$3 }')
        awk: \$(awk --version | head -n1)
        md5sum: \$(md5sum --version | head -n1 | awk '{ print \$4 }')
    END_VERSIONS
    """

    stub:
    """
    touch ${irodsfile.tokenize('/')[-1]}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        irods: \$(ienv | grep version | awk '{ print \$3 }')
        awk: \$(awk --version | head -n1)
        md5sum: \$(md5sum --version | head -n1 | awk '{ print \$4 }')
    END_VERSIONS
    """
}
