# Bash completion for EVG, graphvcf and fastAQ: subcommands, EVG's --software and --mode values, files elsewhere.

_graphvcf_completion()
{
    COMPREPLY=()
    if [[ $COMP_CWORD -eq 1 ]]; then
        COMPREPLY=($(compgen -W 'convert merge recall split breakpoint count filter delly2vcf win' -- "${COMP_WORDS[COMP_CWORD]}"))
    fi
}

_fastAQ_completion()
{
    COMPREPLY=()
    if [[ $COMP_CWORD -eq 1 ]]; then
        COMPREPLY=($(compgen -W 'count sample convert' -- "${COMP_WORDS[COMP_CWORD]}"))
    fi
}

_EVG_completion()
{
    local cur="${COMP_WORDS[COMP_CWORD]}" i
    COMPREPLY=()
    [[ ${COMP_WORDS[COMP_CWORD-1]} == --mode ]] && COMPREPLY=($(compgen -W 'precise fast' -- "$cur")) && return

    # ------ Tool names for every word after --software up to the next option ------
    for ((i = COMP_CWORD - 1; i > 0; i--)); do
        [[ ${COMP_WORDS[i]} == --software ]] && COMPREPLY=($(compgen -W 'VG-MAP VG-Giraffe GraphAligner Paragraph BayesTyper GraphTyper2 PanGenie varigraph' -- "$cur")) && return
        [[ ${COMP_WORDS[i]} == -* ]] && return
    done
}

complete -o default -F _graphvcf_completion graphvcf
complete -o default -F _fastAQ_completion fastAQ
complete -o default -F _EVG_completion EVG EVG.py
