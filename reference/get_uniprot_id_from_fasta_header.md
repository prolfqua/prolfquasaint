# Extract UniProt accessions from FASTA headers

Parses UniProt FASTA headers such as \`sp\|P12345\|PROT1_HUMAN\` in
\`idcolumn\` and adds the accession as the column \`UniprotID\`;
identifiers that are not FASTA headers get \`NA\`.

## Usage

``` r
get_uniprot_id_from_fasta_header(df, idcolumn = "protein_Id")
```

## Arguments

- df:

  data.frame

- idcolumn:

  column with the FASTA headers

## Value

\`df\` with the column \`UniprotID\`

## Examples

``` r
df <- data.frame(protein_Id = c("sp|P12345|PROT1_HUMAN", "tr|A0A0A0|PROT3_HUMAN", "NOFASTA_ID"))
get_uniprot_id_from_fasta_header(df)
#> # A tibble: 3 × 2
#>   protein_Id            UniprotID
#>   <chr>                 <chr>    
#> 1 sp|P12345|PROT1_HUMAN P12345   
#> 2 tr|A0A0A0|PROT3_HUMAN A0A0A0   
#> 3 NOFASTA_ID            NA       
```
