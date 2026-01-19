1. Get a random structure from STCRDab
2. Get the sequence
3. Fold it with AF3 
4. Replace the alpha chain with a random chain taken from other structure
5. Fold it with AF3 -> renumber to chothia !! -> HLT
6. Use this as template file for RFDiff

# Input preparation for AF3
I first downloaded structure `2f53` from STCRDab in IMGT format. I extracted the sequence for alpha (A) and beta (E) chains and the peptide and MHC and folded it with AF3.

RMSD?

Then, I renumbered the AF3 output into IMGT again with ImmunoPDB. I have tested the output in PyMOL and it indeed seems to renumber it properly, highlighting the CDRA and CDRB regions.

To use it in RFDiffusion, I needed to convert it to HLT format. I modified the chothia2HLT script to imgt2HLT and ran it. Again, PyMOL has shown that this has been parsed properly, the CDR regions described in remarks at the end of the file correspond to the CDRs.

To get the hotspot residues, I have decided to select all residues within 5A of CDRA, yielding 

```
[T3,T4,T5,T58,T62,T65,T66,T69,T151,T154,T155,T158]
```

Setting the threshold lower to 3A resulted in these residues.
```
[T4,T5,T65,T155]
```

Since RFDiffusion is taking only 10 % of hotspot into account in each iteration, I have decided to go with the 5A threshold.


# Chosen entries info
- both binding the same mhc type and 9mer peptide
## `2f53`
- Link: [2f53](https://opig.stats.ox.ac.uk/webapps/stcrdab-stcrpred/StrViewer?pdb=2f53)
#### Peptide
```
SLLMWITQC
```

#### MHC
```
HLA-A*0201
```

#### CDR Sequences

| Loop                                                                                                             | Sequence      | Predicted canonical form | CDR Length |
| ---------------------------------------------------------------------------------------------------------------- | ------------- | ------------------------ | ---------- |
| **[CDRB3](https://opig.stats.ox.ac.uk/webapps/stcrdab-stcrpred/CDRViewer?chain=E&pdb=2f53&loop=CDRB3&anchors=)** | ASSYVGNTGELF  | None                     | 12         |
| **[CDRB2](https://opig.stats.ox.ac.uk/webapps/stcrdab-stcrpred/CDRViewer?chain=E&pdb=2f53&loop=CDRB2&anchors=)** | SVSVGM        | None                     | 6          |
| **[CDRB1](https://opig.stats.ox.ac.uk/webapps/stcrdab-stcrpred/CDRViewer?chain=E&pdb=2f53&loop=CDRB1&anchors=)** | MNHEY         | None                     | 5          |
| **[CDRA3](https://opig.stats.ox.ac.uk/webapps/stcrdab-stcrpred/CDRViewer?chain=D&pdb=2f53&loop=CDRA3&anchors=)** | AVRPTSGGSYIPT | None                     | 13         |
| **[CDRA2](https://opig.stats.ox.ac.uk/webapps/stcrdab-stcrpred/CDRViewer?chain=D&pdb=2f53&loop=CDRA2&anchors=)** | IPFWQRE       | None                     | 7          |
| **[CDRA1](https://opig.stats.ox.ac.uk/webapps/stcrdab-stcrpred/CDRViewer?chain=D&pdb=2f53&loop=CDRA1&anchors=)** | DSAIYN        | None                     | 6          |
|                                                                                                                  |               |                          |            |
|                                                                                                                  |               |                          |            |
#### Sequence
```
>2f53_A
KQEVTQIPAALSVPEGENLVLNCSFTDSAIYNLQWFRQDPGKGLTSLLLIPFWQREQTSGRLNASLDKSSGRSTLYIAASQPGDSATYLCAVRPTSGGSYIPTFGRGTSLIVHP
>2f53_B
NAGVTQTPKFQVLKTGQSMTLQCAQDMNHEYMSWYRQDPGMGLRLIHYSVSVGMTDQGEVPNGYNVSRSTTEDFPLRLLSAAPSQTSVYFCASSYVGNTGELFFGEGSRLTVL
```

```
>2F53_4|Chain D|T-cell Receptor, alpha chain|Homo sapiens (9606)
MKQEVTQIPAALSVPEGENLVLNCSFTDSAIYNLQWFRQDPGKGLTSLLLIPFWQREQTSGRLNASLDKSSGRSTLYIAASQPGDSATYLCAVRPTSGGSYIPTFGRGTSLIVHPYIQNPDPAVYQLRDSKSSDKSVCLFTDFDSQTNVSQSKDSDVYITDKCVLDMRSMDFKSNSAVAWSNKSDFACANAFN
>2F53_1|Chain A|HLA class I histocompatibility antigen|Homo sapiens (9606)
GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLGTLRGYYNQSEAGSHTVQRMYGCDVGSDWRFLRGYHQYAYDGKDYIALKEDLRSWTAADMAAQTTKHKWEAAHVAEQLRAYLEGTCVEWLRRYLENGKETLQRTDAPKTHMTHHAVSDHEATLRCWALSFYPAEITLTWQRDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGQEQRYTCHVQHEGLPKPLTLRWE
>2F53_2|Chain B|Beta-2-microglobulin|Homo sapiens (9606)
MIQRTPKIQVYSRHPAENGKSNFLNCYVSGFHPSDIEVDLLKNGERIEKVEHSDLSFSKDWSFYLLYYTEFTPTEKDEYACRVNHVTLSQPCIVKWDRDM
>2F53_3|Chain C|Cancer/testis antigen 1B|null
SLLMWITQC
>2F53_5|Chain E|T-cell receptor, beta chain|Homo sapiens (9606)
NAGVTQTPKFQVLKTGQSMTLQCAQDMNHEYMSWYRQDPGMGLRLIHYSVSVGMTDQGEVPNGYNVSRSTTEDFPLRLLSAAPSQTSVYFCASSYVGNTGELFFGEGSRLTVLEDLKNVFPPEVAVFEPSEAEISHTQKATLVCLATGFYPDHVELSWWVNGKEVHSGVCTDPQPLKEQPALNDSRYALSSRLRVSATFWQDPRNHFRCQVQFYGLSENDEWTQDRAKPVTQIVSAEAWGRAD
```
## `3pwp`
[3pwp](https://opig.stats.ox.ac.uk/webapps/stcrdab-stcrpred/StrViewer?pdb=3pwp)

#### Sequence
```
>3PWP_4|Chain D|A6 TCR alpha chain|Homo sapiens (9606)
KEVEQNSGPLSVPEGAIASLNCTYSDRGSQSFFWYRQYSGKSPELIMSIYSNGDKEDGRFTAQLNKASQYVSLLIRDSQPSDSATYLCAVTTDSWGKLQFGAGTQVVVTPDIQNPDPAVYQLRDSKSSDKSVCLFTDFDSQTNVSQSKDSDVYITDKTVLDMRSMDFKSNSAVAWSNKSDFACANAFNNSIIPEDTFFPS
>3PWP_1|Chain A|HLA class I histocompatibility antigen, A-2 alpha chain|Homo sapiens (9606)
GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLGTLRGYYNQSEAGSHTVQRMYGCDVGSDWRFLRGYHQYAYDGKDYIALKEDLRSWTAADMAAQTTKHKWEAAHVAEQLRAYLEGTCVEWLRRYLENGKETLQRTDAPKTHMTHHAVSDHEATLRCWALSFYPAEITLTWQRDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGQEQRYTCHVQHEGLPKPLTLRWE
>3PWP_2|Chain B|Beta-2-microglobulin|Homo sapiens (9606)
MIQRTPKIQVYSRHPAENGKSNFLNCYVSGFHPSDIEVDLLKNGERIEKVEHSDLSFSKDWSFYLLYYTEFTPTEKDEYACRVNHVTLSQPKIVKWDRDM
>3PWP_3|Chain C|HuD peptide|
LGYGFVNYI
>3PWP_5|Chain E|A6 TCR beta chain|Homo sapiens (9606)
NAGVTQTPKFQVLKTGQSMTLQCAQDMNHEYMSWYRQDPGMGLRLIHYSVGAGITDQGEVPNGYNVSRSTTEDFPLRLLSAAPSQTSVYFCASRPGLAGGRPEQYFGPGTRLTVTEDLKNVFPPEVAVFEPSEAEISHTQKATLVCLATGFYPDHVELSWWVNGKEVHSGVSTDPQPLKEQPALNDSRYALSSRLRVSATFWQDPRNHFRCQVQFYGLSENDEWTQDRAKPVTQIVSAEAWGRAD
```
#### CDR Sequences

|Loop|Sequence|Predicted canonical form|CDR Length|
|---|---|---|---|
|**[CDRB3](https://opig.stats.ox.ac.uk/webapps/stcrdab-stcrpred/CDRViewer?chain=E&pdb=2f53&loop=CDRB3&anchors=)**|ASSYVGNTGELF|None|12|
|**[CDRB2](https://opig.stats.ox.ac.uk/webapps/stcrdab-stcrpred/CDRViewer?chain=E&pdb=2f53&loop=CDRB2&anchors=)**|SVSVGM|None|6|
|**[CDRB1](https://opig.stats.ox.ac.uk/webapps/stcrdab-stcrpred/CDRViewer?chain=E&pdb=2f53&loop=CDRB1&anchors=)**|MNHEY|None|5|
|**[CDRA3](https://opig.stats.ox.ac.uk/webapps/stcrdab-stcrpred/CDRViewer?chain=D&pdb=2f53&loop=CDRA3&anchors=)**|AVRPTSGGSYIPT|None|13|
|**[CDRA2](https://opig.stats.ox.ac.uk/webapps/stcrdab-stcrpred/CDRViewer?chain=D&pdb=2f53&loop=CDRA2&anchors=)**|IPFWQRE|None|7|
|**[CDRA1](https://opig.stats.ox.ac.uk/webapps/stcrdab-stcrpred/CDRViewer?chain=D&pdb=2f53&loop=CDRA1&anchors=)**|DSAIYN|None|6|
```

```

## Swapped chain A from 3pwp into 2f53
```
>3PWP_4|Chain D|A6 TCR alpha chain|Homo sapiens (9606)
KEVEQNSGPLSVPEGAIASLNCTYSDRGSQSFFWYRQYSGKSPELIMSIYSNGDKEDGRFTAQLNKASQYVSLLIRDSQPSDSATYLCAVTTDSWGKLQFGAGTQVVVTPDIQNPDPAVYQLRDSKSSDKSVCLFTDFDSQTNVSQSKDSDVYITDKTVLDMRSMDFKSNSAVAWSNKSDFACANAFNNSIIPEDTFFPS
>2F53_1|Chain A|HLA class I histocompatibility antigen|Homo sapiens (9606)
GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLGTLRGYYNQSEAGSHTVQRMYGCDVGSDWRFLRGYHQYAYDGKDYIALKEDLRSWTAADMAAQTTKHKWEAAHVAEQLRAYLEGTCVEWLRRYLENGKETLQRTDAPKTHMTHHAVSDHEATLRCWALSFYPAEITLTWQRDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGQEQRYTCHVQHEGLPKPLTLRWE
>2F53_2|Chain B|Beta-2-microglobulin|Homo sapiens (9606)
MIQRTPKIQVYSRHPAENGKSNFLNCYVSGFHPSDIEVDLLKNGERIEKVEHSDLSFSKDWSFYLLYYTEFTPTEKDEYACRVNHVTLSQPCIVKWDRDM
>2F53_3|Chain C|Cancer/testis antigen 1B|null
SLLMWITQC
>2F53_5|Chain E|T-cell receptor, beta chain|Homo sapiens (9606)
NAGVTQTPKFQVLKTGQSMTLQCAQDMNHEYMSWYRQDPGMGLRLIHYSVSVGMTDQGEVPNGYNVSRSTTEDFPLRLLSAAPSQTSVYFCASSYVGNTGELFFGEGSRLTVLEDLKNVFPPEVAVFEPSEAEISHTQKATLVCLATGFYPDHVELSWWVNGKEVHSGVCTDPQPLKEQPALNDSRYALSSRLRVSATFWQDPRNHFRCQVQFYGLSENDEWTQDRAKPVTQIVSAEAWGRAD
```

# Modifications
1. renumber to imgt
2. change to hlt

# RFAntibody
