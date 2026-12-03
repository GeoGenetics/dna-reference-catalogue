# NCBI taxonomy snapshot, shared by all sources of a release.

TAXDUMP = f"{BUILD}/taxonomy/ncbi/taxdump"


rule taxdump:
    """Download the NCBI taxonomy (nodes, names, merged and deleted taxIDs)."""
    output:
        nodes=f"{TAXDUMP}/nodes.dmp",
        names=f"{TAXDUMP}/names.dmp",
        merged=f"{TAXDUMP}/merged.dmp",
        delnodes=f"{TAXDUMP}/delnodes.dmp",
        date=f"{TAXDUMP}/TAXDUMP_DATE",
    log:
        f"{BUILD}/logs/taxdump.log",
    shell:
        """
        curl -fsSL --retry 5 --retry-delay 10 --connect-timeout 30 --max-time 1800 \
            https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz \
            -o {TAXDUMP}/taxdump.tar.gz 2> {log}
        tar -xzf {TAXDUMP}/taxdump.tar.gz -C {TAXDUMP} \
            nodes.dmp names.dmp merged.dmp delnodes.dmp
        rm {TAXDUMP}/taxdump.tar.gz
        date "+%Y-%m-%d" > {output.date}
        """