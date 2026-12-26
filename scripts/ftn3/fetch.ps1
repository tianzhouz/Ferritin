New-Item -ItemType Directory work/seqC -Force | Out-Null
$ids=(Import-Csv candidates.csv).PDB
for($j=0;$j -lt $ids.Count;$j+=40){
$block=$ids[$j..([Math]::Min($j+39,$ids.Count-1))]
$q='{entries(entry_ids:'+($block | ConvertTo-Json -Compress)+'){rcsb_id polymer_entities{entity_poly{pdbx_seq_one_letter_code_can type} rcsb_entity_source_organism{ncbi_scientific_name}} assemblies{rcsb_id rcsb_assembly_info{polymer_entity_instance_count_protein polymer_entity_count_protein}}}}'
$x=Invoke-RestMethod -Uri ('https://data.rcsb.org/graphql?query='+[uri]::EscapeDataString($q)) -TimeoutSec 40 -ErrorAction Stop
if($x.errors){throw $x.errors[0].message}
foreach($entry in $x.data.entries){if($entry){$entry | ConvertTo-Json -Depth 12 -Compress | Set-Content ("work/seqC/"+$entry.rcsb_id+".json") -Encoding utf8}}
$j
}

