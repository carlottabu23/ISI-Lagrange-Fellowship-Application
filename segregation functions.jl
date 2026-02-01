function segregation_index(counted, #dict: for each domain/url one value for C, one value for L
                            C_tot,  #total number of C
                            L_tot,  #total number of L
                            v)      #dict of length of each user list
    sum1 = 0.0
    sum2 = 0.0
    N = keys(counted)
    for n in N
        sum1 += (counted[n][1]/C_tot)*(counted[n][1]/v[n])
        sum2 += (counted[n][2]/L_tot)*(counted[n][1]/v[n])
    end
    return sum1-sum2
end

function favorability_score(Cn,Ln) #specific n, do not need the entire vector
    fav = (Cn-Ln)/(Cn+Ln)
    return fav
end


function return_score(domains_sequence::Dict, users_list::Vector)
    return_score_source = Dict{Int64, Float64}() #one key per user
    for (u,seq) in domains_sequence
        if u ∈ users_list
            news_r = 0
            social_r = 0
            sources = source_sequence[u]
            # denominator
            news = count(x -> x=="n", sources)
            social = count(x -> x=="s", sources)
            # associate source type
            inds = unique(i -> seq[i], eachindex(seq))
            domains = seq[inds]
            type = sources[inds]

            for i in 1:length(domains)
                returned = count(x->x==domains[i], seq)
                if returned > 1
                    if type[i] == "s"
                        social_r += returned
                    else
                        news_r += returned
                    end
                end
            end
            if (news!=0 || social!=0) && (news_r!=0 || social_r!=0) #avoid zero denominator but also users who did not repeat any source
                return_score_source[u] = (social_r-news_r)/(social+news)
            elseif (news_r == 0 && social_r == 0)
                return_score_source[u] = NaN
            end
        end
    end
    return return_score_source
end

function users_list(df::DataFrame, col::Symbol)
    grouped = groupby(df, col)
    list = Dict{String, Vector{Int}}()
    for g in grouped
        key = g[1, col]  # value of this group
        users = unique(g.user_id)  # all unique users in this group
        list[string(key)] = users
    end 
    return list
end