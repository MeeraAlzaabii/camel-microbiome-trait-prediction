
import csv
rows=list(csv.DictReader(open('/home/meera.alzaabi/claude-science-jobs/fcmp_ref/ena_PRJNA1119051.tsv'),delimiter='\t'))
with open('/home/meera.alzaabi/claude-science-jobs/fcmp_run/samples.tsv','w') as f:
    f.write('run\tsid\talias\turl1\turl2\tmd5_1\tmd5_2\n')
    for r in sorted(rows,key=lambda r:(len(r['sample_alias'].split()[-1]),r['sample_alias'].split()[-1])):
        u=r['fastq_ftp'].split(';'); m=r['fastq_md5'].split(';')
        assert len(u)==2 and u[0].endswith('_1.fastq.gz') and u[1].endswith('_2.fastq.gz')
        f.write('\t'.join([r['run_accession'], r['sample_alias'].split()[-1], r['sample_alias'], u[0], u[1], m[0], m[1]])+'\n')
print(len(rows),'samples written')
