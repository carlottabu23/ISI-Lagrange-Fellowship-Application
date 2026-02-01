## CREATE GRAPHS

# CONVERT A SEQUENCE INTO EDGES
function sequence_to_edges(seq::AbstractVector; keepisolated=true)

    edges = Tuple{eltype(seq), Union{eltype(seq), Missing}}[]

    #check if the sequence is long enough
    if keepisolated
        if length(seq) < 2
            push!(edges, (seq[1], missing))
        else
            for i in 1:length(seq)-1
                push!(edges, (seq[i], seq[i+1]))
            end
        end
    else 
        if length(seq) < 2
            return Tuple{eltype(seq), eltype(seq)}[]  #eltype recognize the type of the element
        end

        for i in 1:length(seq)-1
            push!(edges, (seq[i], seq[i+1]))
        end
    end
    return edges
end

# REMOVE WEIGHTS
function remove_weights(edge_list::AbstractVector{<:Tuple{T, T}}) where T
    edge_set = Set{Tuple{T, T}}()

    for (a, b) in edge_list
        # ternary operator: condition ? if_true : if_false
        edge = a == b ? (a, b) : (min(a, b), max(a, b))  # normalize non-loops
        push!(edge_set, edge)
    end

    return collect(edge_set)
end

# BUILD A GRAPH FROM AN EDGE LIST
function build_graph(edges; direct=false, selfloops=true, node_data = false)
    
    converted_edges = [(string(src), string(dst)) for (src, dst) in edges if !ismissing(dst)]
    
    # define the empty metagraph weighted
    if !node_data
        if direct
            mg = MetaGraph(
                DiGraph(),  #underlying graph 
                String, #nodes label 
                Nothing, #vertex data
                Float64, #edge data (here, is weight)
                nothing, #graph data
                identity, #function transforming edge metadata into weight
                0 #default weight, value returned in case an edge does not exists 
                )
        else 
            mg = MetaGraph(Graph(), String, Nothing, Float64, nothing, identity, 0)
        end
    else
        if direct
            mg = MetaGraph(DiGraph(), String, Float64, Float64, nothing, identity, 0)
        else 
            mg = MetaGraph(Graph(), String, Float64, Float64, nothing, identity, 0)
        end
    end

    #fill the graph

    #create the list of edges with associated weights
    edge_counts = Dict{Tuple{String, String}, Int}()

    for (src, dst) in converted_edges
        if !selfloops && src == dst
            continue
        end

        if direct
            edge_counts[(src, dst)] = get(edge_counts, (src, dst), 0) + 1
        else
            edge_counts[(minimum((src,dst)), maximum((src,dst)))] = 
                    get(edge_counts, (minimum((src,dst)),maximum((src,dst))), 0) + 1
        end
    end

    #create the list of indices
    #all_nodes = Set(Iterators.flatten(converted_edges))

    if !node_data
        all_nodes = Set{String}()
        for (a, b) in edges
            push!(all_nodes, string(a))
            if !ismissing(b)
                push!(all_nodes, string(b))
            end
        end
        #add vertices
        for i in all_nodes
            mg[i] = nothing
        end
    else 
        all_nodes = Dict{String, Int}()
        for (a, b) in edges
            all_nodes[string(a)] = get(all_nodes, string(a), 0) + 1
            if !ismissing(b)
                all_nodes[string(b)] = get(all_nodes, string(b), 0) + 1
            end
        end
        #add vertices
        for (n,v) in all_nodes
            mg[n] = v
        end
    end

    #add edges
    for ((src, dst), weight) in edge_counts
        mg[src,dst] = weight
    end

    return mg
end

# GRAPHS MERGING
function merge_metagraphs(graphs)
    n_graphs = length(graphs)
    mg = MetaGraph(Graph(), String, Float64, Float64, ed -> ed, identity, 0)

    # Collect sums first
    node_weights = Dict{String, Float64}()
    edge_weights = Dict{Tuple{String, String}, Float64}()

   for g in graphs
        # vertices
        for v in vertices(g)
            l = label_for(g,v)
            w = g[l]
            node_weights[l] = get(node_weights, l, 0.0) + w
        end

        # edges
        for e in edges(g)
            weight = Graphs.weights(g)
            u, v = e.src, e.dst
            key = u <= v ? (u, v) : (v, u)  # canonical order
            w = weight[key[1],key[2]]
            lkey = (label_for(g,key[1]), label_for(g,key[2]))
            edge_weights[lkey] = get(edge_weights, lkey, 0.0) + w
        end
    end

    # Normalize by total number of graphs (treat missing as 0)
    for (k,v) in node_weights
    node_weights[k] = v/n_graphs
    end
    for (k,v) in edge_weights
        edge_weights[k] = v/n_graphs
    end

    # add vertices with metadata
    for (v, w) in node_weights
        mg[v] = w
    end

    # add edges with metadata
    for ((u, v), w) in edge_weights
        mg[u,v] = w
    end

    return mg
end

#PROJECTION OF BIPARTITE GRAPH (adapted from NetworkX, not present in MetaGraph.jl)
function weighted_projected_graph(bg::MetaGraph, nodes::Vector{Any}; original_weights = false)
    
    #check the given graph is bipartite
    if !(is_bipartite(bg))
        return println("The given graph is not bipartite.")
    end
    
    #check of number of nodes
    n_top = nv(bg.graph) - length(nodes)
    if n_top < 1
        error("Number of projection nodes ≥ total graph nodes. Check for duplicates or invalid partition.")
    end

    #empty graph (initialization)
    T = typeof(bg).parameters

    label_type    = T[3]
    vertex_data   = T[4] 
    edge_data     = T[5] 
    graph_data    = T[6]

    pg = MetaGraph(Graph(), label_type, vertex_data, edge_data, graph_data, identity, 0)

    #save nodes and labels
    node_map = Dict{Int, Tuple{Int,String}}()
    for (i, node) in enumerate(nodes)
        node_map[node] = (i, label_for(bg,node))
        # node is the index in the main graph
        # i is the index in the new graph
    end

    #create edges (look for 2nd neighbors)
    weight_matrix = Graphs.weights(bg)
    edge_count = Dict{Tuple{String,String}, Int}()
    bg_undirected = Graph(bg) #transform in undirected graph

    if original_weights
        for (n,i) in node_map
            for u in neighbors(bg_undirected,n)
                for v in neighbors(bg_undirected,u)
                    if v != n
                        # labeled edge update
                        # we have to take into acount the fact that the graph could de directed
                        if is_directed(bg)
                            edge_count[(i[2],node_map[v][2])] = get(edge_count,(i[2], node_map[v][2]), 0) + max(weight_matrix[n,u],weight_matrix[u,n])*max(weight_matrix[v,u],weight_matrix[u,v])
                        else
                            edge_count[(i[2],node_map[v][2])] = get(edge_count,(i[2], node_map[v][2]), 0) + weight_matrix[n,u]*weight_matrix[u,v]
                        end
                    end
                end
            end
        end       
    else 
        for (n,i) in node_map
            u_neigh = neighbors(bg_undirected,n) #this are on the other part of bg
            
            scn_neigh = collect(Iterators.flatten((neighbors(bg_undirected,u) for u in u_neigh)))
            filter!(x->x≠n,scn_neigh)

            for k in scn_neigh
                v_label = node_map[k][2]
                edge_count[(i[2], v_label)] = get(edge_count, (i[2], v_label), 0) + 1
            end
        end 
    end
    

    for (_,i) in node_map
        pg[i[2]] = nothing
    end

    #add edges
    for ((src, dst), w) in edge_count
        pg[src,dst] = w
    end

    return pg
end


## NETWORK PROPERTIES

# DENSITIES
function density_selfloops(g)
    n = nv(g)
    emax = (n*(n+1))/2
    d = ne(g)/emax
    return d
end

#here g is a graph that in principle has self-loops.
#that is why we need a new function and we can't use directly the Graphs.density(g) one
function density_noselfloops(g)
    n = nv(g)
    emax = (n*(n-1))/2
    n_sl = Graphs.num_self_loops(g)
    d = (ne(g)-n_sl)/emax
    return d
end

# AVERAGE DEGREE WITH WEIGHTS
function average_weighted_degree(
    g::MetaGraph;
    count_self_loops_twice::Bool = true,
    default_weight::Real = 0
    )
    W = Graphs.weights(g) #weight matrix through metagraphsnext
    n = nv(g) #number of vertices
    sum_deg = 0.0 #needed to average

    for i in 1:n #loop through vertices
        # upper triangle (since undirected: symmetric matrix: we focus only on half)
        for j in i:n
            if W[i,j]!=default_weight
                w = W[i,j]
                #diagonal (self-loops)
                if i == j
                    sum_deg += count_self_loops_twice ? 2w : w
                #off-diagonal
                else
                    sum_deg += 2w #2 is because we are just looking at half of the matrix
                end
            end
        end
    end

    #average
    return sum_deg / n
end

# CREATE DICTIONARY CONTAINING DOMAIN, VERACITY AND TOPIC
# one dict for each tweet, with original index as key
# each value contains: url_domain, review_category, main_topic
function extract_domain_info(data::DataFrame)
    domains = Dict{Any,Dict{Any,Any}}()
    for row in eachrow(data)
        index = row.index
        url_domain = row.new_url_domain_r
        review_category = row.review_category
        topic = row.main_topic
        source = row.source_type
        time = row.timestamp
        domains[index] = Dict(
            "url_domain" => url_domain,
            "review_category" => review_category,
            "topic" => topic,
            "source" => source,
            "time" => time
        )
    end
    return domains
end

# one dictionary for each url
function extract_url_info(data::DataFrame, selected_urls)
    urls = Dict{Any,Dict{Any,Any}}()
    filtered_data = data[data.url .∈ Ref(selected_urls), :] #apply in(x, selected_names) for every x in df.name
    grouped_data = groupby(filtered_data, :url)

    for u in grouped_data #look inside each sub dataframe, one per url
        url = first(u.url)
        review_category = first(u.review_category)
        topic = first(u.main_topic)
        users = u.user_id
        domain = first(u.new_url_domain_r)

        urls[url] = Dict(
            "review_category" => review_category,
            "topic" => topic,
            "users" => users,
            "domain" => domain
        )
    end
        #=for row in eachrow(data)
            if !haskey(urls, row.url)
                url = row.url
                review_category = row.review_category
                topic = row.main_topic
                
                urls[url] = Dict(
                    "review_category" => review_category,
                    "topic" => topic
                )
            end
        end=#
    
    return urls
end

# CREATE USER NETWORK WITH DOMAINS DICTIONARY (alternative to domain_list, useful for reshuffling)
# assign domain info to users through index
# using a reshuffled index permutations can be performed easily
function create_user_network(users::Vector{Int}, #list of users
                            index::Vector{Int}, #list of index (easy to shuffle)
                            domains::Dict{Any,Dict{Any,Any}})
    user_network = Dict{Int64, Vector{Dict{Any,Any}}}()
    for i in 1:length(users)
        user = users[i] #select user
        idx = index[i] #select index (can be shuffled, so may not be in cardinal order)
        domain = domains[idx]

        push!(get!(user_network, user, []), domain)
    end
    return user_network
end 

# ASSIGN (veracity) CATEGORIES TO USERS
# returns the category of the user based on the number of false reviews
function assign_categories(veracity_list::Any, categories_cutoffs::Vector{Int})
    
    false_count = count(==("false"),veracity_list ) #count falses
        
    if false_count == 0
        user_category = 1 # if no false, assign category 1 (reliable)
    else
        cat = 2 #category name
        for c in categories_cutoffs
            if false_count < c
                user_category = cat # assign category based on the cutoff
                break
            end
            cat += 1 # increment category index
            user_category = cat
        end
    end
    
    return user_category
end 
