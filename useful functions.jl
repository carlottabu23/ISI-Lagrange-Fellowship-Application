# LOGARITHMIC BINNING
function logarithmic_binning(points, given_min=-1, given_max=-1; base=2.0)
    #BASE 2 is the most used based, trade-off between stability and readability
    #normalize=true: allow the user to choose if she wants probabilities or raw count

    #check the data is not empty
    if isempty(points) 
        return [], []
    end

    edges = []
    #condition ? value_if_true : value_if_false
    minvalue = given_min==-1 ? minimum(points) : given_min
    maxvalue = given_max==-1 ? maximum(points) : given_max

    push!(edges, minvalue*2/(1+base))
    i = 2
    while edges[i-1]<maxvalue
        push!(edges, edges[i-1]*base)
        i+=1
    end
    
    #degrees assignment: quick way is to exploit the Histogram distribution and fit the data in
    h = StatsBase.fit(Histogram, points, edges; closed=:left)
        #we ask to fit our data to a specific distibution, an histogram in this case
        #give all data (degrees) and the intervals (edges)
        #closed is used to specify which edge is included for each interval

    #exploit the geometric mean to find the center of each bin
    bin_centers = []
    append!(bin_centers, [sqrt(h.edges[1][i] * h.edges[1][i+1]) for i in 1:(length(h.weights))])
    # h is an Histogram object: contains 3 fields;
        # .edges = bar edges
        # .weights = frequencies (if explicitely asked for, otherwise simply the count) of nodes in each bar: we use this because its length is the # of bars            

    #probability distribution
    weights = vcat(h.weights)
    bin_sizes = [h.edges[1][i+1]-h.edges[1][i] for i in 1:length(h.weights)]
    probabilities = [weights[i]/sum(weights)/bin_sizes[i] for i in 1:length(h.weights)]

    return bin_centers, probabilities
end

#BINNING WITH 2 VARIABLES
function get_bin(bins, value=1)
    value_bin = (-1,-1) #tuple

    for i in 1:(length(bins)-1)

        ll = bins[i] #lower limit
        ul = bins[i+1] #upper limit

        if ll <= value < ul
            value_bin = (ll,ul) #assign the value to the correspondent bins
        end
    end

    return value_bin
end

function twovar_logbinning(x, y, factor=2)

    #step 1: generate bins
    bins = []
    minvalue = minimum(x)
    maxvalue = maximum(x)

    push!(bins, minvalue*2/(1+factor))
    i = 2
    while bins[i-1]<maxvalue
        push!(bins, bins[i-1]*factor)
        i+=1
    end

    #step 2: fill the bins
    bins_dict = Dict{Tuple{Float64, Float64}, Vector{Tuple{Float64, Int64}}}()
    # keys: tuple containing edges of the bins
    # values: vector of tuples; each tuple is the x value and its original index (to recover the y value)
    for i in eachindex(x)
        ll,ul = get_bin(bins, x[i])
        k = (ll,ul)
        push!(get!(bins_dict, k, Float64[]), (x[i], i))
    end

    #step 3: find bins centers and mean of the second variable
    c = [] #bins mean points
    a = [] #average of y value 

    for (k,v) in bins_dict
        push!(c, (k[1]+k[2])/2) # center around the mean of the bin (can be done also in other ways)
        indices = [t[2] for t in v]
        push!(a, mean(y[indices]))
    end

    return c,a
end

# CONVERT FROM STRING TO INF,NAN (USEFUL WITH JSON SAVED DICTS)
function safe_parse_float(v)
    if v == "NaN"
        return NaN
    elseif v == "Inf"
        return Inf
    elseif v == "-Inf"
        return -Inf
    else
        return parse(Float64, v)
    end
end

#STRING INTO binary
function str_to_bin(str::String)
    bin = join([bitstring(Int(c))[end-7:end] for c in str])
    arr = [parse(Int, ch) for ch in bin]
    return arr
end

# IMPORT DATA (modify the selection as needed)
function import_data(needed_columns::Vector{Symbol})
    data = DataFrame(CSV.File(GzipDecompressorStream(open("[...].gzip")), 
        select=needed_columns));
    
    #select users with at least 2 tweets (even if equals)
    user = needed_columns[1]
    dom = needed_columns[2]
    users_count = combine(groupby(data, user)) do sub_df
        (user_id = sub_df[1, user], url_domain_number = length(sub_df[:, dom]))
    end
    selected_users = users_count[users_count.url_domain_number .> 1, :user_id]
    data = data[in.(data[:, user], Ref(selected_users)), :]

    #select only users with more than 3 different domains
    #=user = needed_columns[1]
    dom = needed_columns[2]
    users_count = combine(groupby(data, user)) do sub_df
        (user_id = sub_df[1, user], url_domain_number = length(unique(sub_df[:, dom])))
    end
    selected_users = users_count[users_count.url_domain_number .> 3, :user_id]
    data = data[in.(data[:, user], Ref(selected_users)), :]=#
    
    #=retweetid = needed_columns[4]
    tweetid = needed_columns[2]
    never_retweeted_count = combine(groupby(data, retweetid)) do sub_df
        (retweetid = sub_df[1, retweet_id], tweet_number = length(sub_df[:, tweetid]))
    end
    
    selected_tweets = never_retweeted_count[never_retweeted_count.tweet_number .== 1, :retweetid]
    data = data[in.(data[:, retweetid], Ref(selected_tweets)), :] =#

            #filter certain rows
    #filtered_data = data[data.url .∈ Ref(selected_urls), :] #apply in(x, selected_names) for every x in df.name
    
    return data # DataFrame(filtered_rows)
end

function import_users(userlist, needed_columns::Vector{Symbol})
    df = DataFrame(CSV.File(open("[...].csv"), 
        select=needed_columns))
    
    #selected_rows = [r for r in eachrow(df) if df.user_id ∈ userlist] #NO because it does not keep DataFrame format

    df_selected = df[in.(df.user_id, Ref(userlist)), :]
    # boolean vector true for rows containing the selected element, : to keep the entire row
    # Ref checks the vector as a whole instead that element by element, avoid dimension mismatches

    return df_selected
end

#remove a column and a row from a matrix
function remove_row_col(A, i, j)
    return A[setdiff(1:end, i), setdiff(1:end, j)]
end

# 75th percentile
q75(x) = quantile(x, 0.75)

# mean of top 25%
function top25mean(x)
    n = length(x)
    k = max(1, ceil(Int, 0.25*n))  # top 25% count
    return mean(sort(x)[end-k+1:end])
end