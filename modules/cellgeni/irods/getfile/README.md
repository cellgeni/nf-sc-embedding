# cellgeni/irods/getfile

## Summary

Downloads a file from iRODS to the local working directory and verifies its integrity
by comparing the local MD5 checksum against the iRODS-recorded checksum. The process
exits with an error if the file does not exist on iRODS or if the checksums do not match.

## Inputs

| Name | Type | Description |
|---|---|---|
| `meta.id` | string | Sample identifier. |
| `irodsfile` | string | Full iRODS path to the file to download (e.g. `/seq/illumina/runs/12345/12345_1#1.cram`). |

## Outputs

| Name | File(s) | Description |
|---|---|---|
| `file` | `*` | The downloaded file in the task working directory. |
| `versions` | `versions.yml` | YAML file recording the versions of iRODS iCommands, awk, and md5sum. |

## Usage

```nextflow
include { IRODS_GETFILE } from 'cellgeni/irods/getfile'

IRODS_GETFILE(
    channel.of([[id: 'sample1'], '/seq/illumina/runs/12345/12345_1#1.cram'])
)
```

## License

MIT
