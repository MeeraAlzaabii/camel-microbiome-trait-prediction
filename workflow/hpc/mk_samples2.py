
import csv
ena={r['run_accession']:r for r in csv.DictReader(open('/home/meera.alzaabi/claude-science-jobs/fcmp_ref/ena_PRJNA1119051.tsv'),delimiter='\t')}
rows=[l.rstrip('\n').split('\t') for l in open('/home/meera.alzaabi/claude-science-jobs/fcmp_run/samples.tsv')][1:]
with open('/home/meera.alzaabi/claude-science-jobs/fcmp_run/samples2.tsv','w') as f:
    f.write('run\tsid\talias\tpairs\n')
    for r in rows: f.write('\t'.join([r[0], r[1], r[2], ena[r[0]]['read_count']])+'\n')
print(len(rows),'rows')
