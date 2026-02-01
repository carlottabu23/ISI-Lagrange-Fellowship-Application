#RANDOM ENTROPY 
function random_entropy(vector::AbstractVector{String})
    #compute the random entropy of a vector
    nver = length(Set(vector)) #number of unique elements
    s_rand = round(log2(nver), digits=13)
    return s_rand
end

# SHANNON ENTROPY
function shannon_entropy(vector::AbstractVector{String})
    #compute the shannon entropy of a vector
    rep = countmap(vector)
    tot = length(vector)
    s = 0
    for (_, r) in rep
        p = r/tot
        s += p*log2(p)
    end
    s_shun = -s #shannon entropy is the negative of the sum
    return round(s_shun, digits = 13)
end

#AVERAGE RANDOM OR SHANNON ENTROPY PER CATEGORY
#Compute average shannon entropy per category given list of domains and list of veracity
function get_cat_entropy(e::string, user_network::Dict{Int64, Vector{Dict{Any,Any}}},
                            categories_cutoffs::Vector{Int})

    cat_entropy = Dict{Int64, Vector{Float64}}()

    for (k,v) in user_network
        dom = [x["url_domain"] for x in v] #extract domains from the user network
        ver = [x["review_category"] for x in v] #extract veracity from the user network
        if lowercase(e) == "random"
            s_unc = round(random_entropy(dom), digits=15) #compute random entropy of the user
            cat = assign_categories(ver, categories_cutoffs) #assign categories to user
            push!(get!(cat_entropy, cat, Float64[]), s_unc) #push the entropy in the category vector
        elseif lowercase(e) == "shannon"
            s_unc = round(random_entropy(dom), digits=15) #compute random entropy of the user
            cat = assign_categories(ver, categories_cutoffs) #assign categories to user
            push!(get!(cat_entropy, cat, Float64[]), s_unc) #push the entropy in the category vector
        else 
            print("Requested entropy not valid")
            return
        end
    end
    return cat_entropy
end

#ENTROPY OVER A DATASET SEPARATED BY PROPENSITY SCORE MATCHING
function entropy_propensity_matching2(data::DataFrame, users_data::DataFrame)
    data = copy(data) #don't mutate caller data
    data.year = year.(data.timestamp) #add column with year
    data.period = ifelse.(data.year .< 2020, :pre, :post) #add column with period

    # sequence length per user per period
    seq_lengths = combine(
        groupby(data, [:user_id, :period]),
        nrow => :sequence_length
    )
    # reshape to wide format
    seq_lengths = unstack(
    seq_lengths,
        :period,
        :sequence_length,
        fill = 0
    )
    rename!(seq_lengths, Dict(
        :pre => :length_pre2020,
        :post => :length_post2020
    ))

    #merge all users characteristics
    users_cov = innerjoin(
        users_data[:, [:user_id, :nfollowers, :nfollowing, :ntweets]],
        seq_lengths,
        on = :user_id)
    #add column for treatment indicator
    users_pre = select(users_cov,
        :user_id,
        :nfollowers,
        :nfollowing,
        :ntweets,
        :length_pre2020 => :sequence_length
        )
    users_pre.treatment .= 0
    users_post = select(users_cov,
        :user_id,
        :nfollowers,
        :nfollowing,
        :ntweets,
        :length_post2020 => :sequence_length
        )
    users_post.treatment .= 1
    users_covid = vcat(users_pre, users_post)
    #clean df
    users_covid = dropmissing(
                    users_covid,
                    [:ntweets, :nfollowers, :nfollowing, :sequence_length]
                    )
    users_covid = users_covid[users_covid.sequence_length .> 0, :]
    #add log tranforms
    transform!(users_covid,
            :ntweets => ByRow(x -> log(x + 1)) => :log_tweets,
            :nfollowers => ByRow(x -> log(x + 1)) => :log_followers,
            :nfollowing => ByRow(x -> log(x + 1)) => :log_following,
            :sequence_length => ByRow(x -> log(x + 1)) => :log_length
            )
    
    #propensity score matching
    m = matchit(users_covid, @formula(treatment ~ log_tweets + log_followers + log_following + log_length))
    matched_df = m.matched
    
    #entropy per user per period
    entropy_df = combine(
        groupby(data, [:user_id, :period]),
        :new_url_domain_r => (x -> random_entropy(collect(x))) => :random_entropy,
        :new_url_domain_r => (x -> shannon_entropy(collect(x))) => :shannon_entropy
        )

    matched_df.period = ifelse.(matched_df.treatment .== 0, :pre, :post)
    matched_df = leftjoin(
                            matched_df,
                            entropy_df,
                            on = [:user_id, :period]
                            )
    
    mean_entropy = [
            mean(matched_df.random_entropy[matched_df.treatment .== 0]),
            mean(matched_df.random_entropy[matched_df.treatment .== 1]),
            mean(matched_df.shannon_entropy[matched_df.treatment .== 0]),
            mean(matched_df.shannon_entropy[matched_df.treatment .== 1])
            ]

    return mean_entropy, matched_df
end