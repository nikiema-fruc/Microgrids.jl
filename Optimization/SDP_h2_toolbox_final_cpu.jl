# Load Microgrid prior using this file
using Interpolations, Base.Threads, LinearAlgebra, Base.Iterators, Distributions,FreqTables,StatsBase
using Microgrids

# Structure describing the state of the Microgrid
struct State
    Pnl::Float64
    LoH::Float64
    Ebatt::Float64
    δ::Int64
end

"""
    State(a::NTuple{6, Float64})

TBW
"""
function State(a::NTuple{4,Any})
    State(a[1], a[2], a[3], a[4])
end

struct Time
    hi::Float64
    di::Int64
    mi::Int64
end


"""
    bt_bounds( x::State,mg::Microgrid)

TBW
"""
function bt_bounds(x::State, mg::Microgrid)
    bt = mg.storage
    dt = mg.project.timestep
       
        
        Pdis_max = min((x.Ebatt - bt.energy_rated * bt.SoC_min) / ((1.0 + bt.loss_factor) * dt), bt.energy_rated * bt.discharge_rate)
        Pcha_max = max((x.Ebatt - bt.energy_rated * bt.SoC_max) / ((1.0 - bt.loss_factor) * dt), -bt.energy_rated * bt.charge_rate)

    return Pcha_max, Pdis_max
end



"""
    h2_bounds( x::State,mg::Microgrid)

TBW
"""
function h2_bounds(x::State, mg::Microgrid)

    el = mg.electrolyzer[1]
    fc = mg.dispatchables.fuel_cell[1]
    hytank = mg.tanks.h2Tank
    dt = mg.project.timestep
    
  Pel_min, Pfc_min = -el.power_rated * el.minimum_load_ratio, fc.power_rated * fc.minimum_load_ratio

   
    Pel_max = ifelse((x.LoH - hytank.capacity * hytank.max_filling_ratio) * el.consumption_slope / dt > Pel_min, 0.0, max((x.LoH- hytank.capacity * hytank.max_filling_ratio) * el.consumption_slope / dt, -el.power_rated))
 

   
    Pfc_max = ifelse((x.LoH- hytank.capacity * hytank.min_filling_ratio) / (fc.consumption_slope * dt) < Pfc_min, 0.0, min((x.LoH - hytank.capacity * hytank.min_filling_ratio) / (fc.consumption_slope * dt), fc.power_rated))
    
    #Pel_min=ifelse(Pel_min>=Pel_max,Pel_min,Pel_max)
    Pfc_min=ifelse(Pfc_min<=Pfc_max,Pfc_min,Pfc_max)
    Pel_min=max(Pel_min,Pel_max)
    #Pfc_min= min(Pfc_min,Pfc_max)
    #return Pel_max, Pfc_max, max(Pel_min,Pel_max), min(Pfc_min,Pfc_max)
    return Pel_max, Pfc_max,Pel_min, Pfc_min
    
end

"""
    u_bounds( x::State,mg)

TBW
"""
function u_bounds(x::State, mg)
   
   #pel_min et max sont négatifs
   Pel_max, Pfc_max,Pel_min,Pfc_min = h2_bounds(x, mg)
    Pbt_min, Pbt_max = bt_bounds(x, mg)

    if x.Pnl >= 0.0
        umax = min(Pbt_max, x.Pnl+abs(Pel_max))
        umin = max(Pbt_min,min(x.Pnl-Pfc_max,Pbt_max))
    else
         umax = min(max(x.Pnl-(Pel_max),0.0f0),Pbt_max)
        #umax = min(max(x.Pnl+abs(Pel_max),Pbt_min),Pbt_max)
        umin = max(Pbt_min, x.Pnl- Pfc_max)
    end

    return umin,umax
end




"""
    u_range!(u_range,x::State,mg,step=100,db=10,da=10)

TBW
"""
function u_range!(u_range, x,mg,step=100, db=10, da=10,dc=10)
    umin,umax = u_bounds(x,mg)
    Pel_max, Pfc_max,Pel_min, Pfc_min= h2_bounds(x, mg)
    Pnl=x.Pnl
    na = da
    nb = db
    nc =dc
    p1 = x.Pnl - Pfc_min
    p2 =x.Pnl+abs(Pel_min) 
    nu = 0
    
    #  u_range=zeros(25)

    
    
    if Pnl>=0.0f0
        if umin<=0.0f0 # part a 
            if p1>=0.0f0
                na = min(Int(div(-umin, step) + 2), da)
                    
                for i = 0:na-1
                    u_range[i+1] = umin + (i * (-umin)) / (na - 1)
                end
                nu+=na
            else
                na = min(Int(abs(div(-umin+p1, step))+ 2), da)
               
                  
                for i = 0:na-1
                    u_range[i+1] = umin + (i * (p1-umin)) / (na - 1)
                end
                nu+=na
            end
        end
        if p1<0.0f0   #part b
            if umax>=Pnl
                u_range[nu+1]=Pnl
                nu+=1
            end
        else
            if umax<p1
                nb=min(Int(div(umax-max(umin,0.0f0), step) + 2), db)
                for i = nu:nu+nb-1
                    u_range[i+1] = max(umin,0.0f0) + ((i-nu) * (umax-max(umin,0.0f0))) / (nb - 1)
                end
                nu+=nb
            else
                nb=min(Int(div(p1-max(umin,0.0f0), step) + 2), db)
                for i = nu:nu+nb-1
                    u_range[i+1] = max(umin,0.0f0) + ((i-nu) * (p1-max(umin,0.0f0))) / (nb - 1)
                end
                nu+=nb
                if umax>=Pnl
                    u_range[nu+1]=Pnl
                    nu+=1
                end
            end
        end

        if umax>=Pnl+ abs(Pel_min) #part c
            nc=min(Int(div(umax-(Pnl+ abs(Pel_min)), step) + 2), dc)
            for i = nu:nu+nc-1
                u_range[i+1] = Pnl+ abs(Pel_min) + ((i-nu) * (umax-(Pnl+ abs(Pel_min)))) / (nc - 1)
            end
            nu+=nc
        end
    else
        if umax>=0.0f0 #part a 
            
            na = min(Int(div(umax, step) + 2), da)
                
            for i = 0:na-1
                u_range[i+1] =  (i * (umax)) / (na - 1)
            end
            nu+=na
            if p2>0.0
                u_range[nu+1]=p2
                nu+=1
            end
            
        end
        if umin>Pnl#part b
            if umin<=p2<=min(0.0f0,umax)
                u_range[nu+1]=p2
                nu+=1
            end
             nb = min(Int(div(min(0.0f0,umax)-umin, step) + 2), db)
            for i = nu+nb-1:-1:nu #ensure that the last command in umin
                j=2nu+nb-i
                u_range[j] = umin + ((i-nu) * (min(0.0f0,umax)-umin)) / (nb - 1)
                
            end
            nu+=nb
           
        else
            nb = min(Int(div(min(0.0f0,umax)-Pnl, step) + 2), db)
           if umin<=p2<=min(0.0f0,umax)
                u_range[nu+1]=p2
                nu+=1
            end
            for i = nu+nb-1:-1:nu
                j=2nu+nb-i
                u_range[j] = Pnl+ ((i-nu) * (min(0.0f0,umax)-Pnl)) / (nb - 1)
                
            end
             nu+=nb
           
           
        end
        
        if umin<=Pnl #part c
            if umin<=p1<=0.0
                u_range[nu+1]=p1
                nu+=1
            end
            nc = min(Int(div(Pnl-umin, step) + 2), dc)
                
            for i = nu:nu+nc-1
                u_range[i+1] = umin+ ((i-nu) * (Pnl-umin)) / (nc - 1)
            end
            nu+=nc
        end
        
    end

    return nu
end

function u_range_mod!(u_range, x,mg)
   
    umin,umax = u_bounds(x,mg)
    Pel_max, Pfc_max,Pel_min, Pfc_min= h2_bounds(x, mg)
    Pnl=x.Pnl
    p1 = Pnl - Pfc_min
    p2 = Pnl+abs(Pel_min) 
    p3 = Pnl + abs(Pel_max)
    nu = 0
    p4= Pnl - Pfc_max
     
    u1=ifelse(Pnl>=0.0f0,ifelse(p1<umax<Pnl,p1,min(umax,Pnl)),max(umin,Pnl))
   # u2=ifelse(Pnl>=0.0f0,ifelse(p1<0.0f0,ifelse(umax>=Pnl,Pnl,max(p1,umin)),max(0.0f0,umin)),ifelse(p2<0.0f0,min(umax,0.0f0),max(umin,Pnl)))
    u2=ifelse(Pnl>=0.0f0,ifelse(p1<0.0f0,ifelse(umax>=Pnl,Pnl,max(p1,umin)),max(0.0f0,umin)),ifelse(p2<0.0f0,min(max(umin,p3),0.0f0),max(umin,Pnl)))
        #u3=Pbt_min
    #  u_range=zeros(25)
    
    if umin<=p4<=umax
        u_range[nu+1]=p4
        nu+=1
    end
    
    if umin<=p3<=umax
        u_range[nu+1]=p3
        nu+=1
    end
    if umin<=p2<=umax
        u_range[nu+1]=p2
        nu+=1
    end
    if umin<=p1<=umax
        u_range[nu+1]=p1
        nu+=1
    end
    """
     if umin<=0.0f0<=umax
        u_range[nu+1]=0.0f0
        nu+=1
    end
    """
    u_range[nu+1]=u2
    nu+=1
    u_range[nu+1]=u1
    nu+=1

    return nu
end

"""
    dynamic(x::State,Pbt::Float64,w::Float64,time_next::Vector{Float64},rep_days::Array{Float64, 2},rep_days_dev::Array{Float64, 2},mg)

TBW
"""
function dynamic(x::State, Pbt::Float64,Pnl_next::Float64, mg,h2=true)

    bt = mg.storage

    el = mg.electrolyzer[1]
    fc = mg.dispatchables.fuel_cell[1]

    dt = mg.project.timestep
    # next net load submit to the uncertainty
    Pel_max, Pfc_max, Pel_min, Pfc_min = h2_bounds(x, mg)
    #level of hydrogen update 
    Pnl = x.Pnl

    δ_next = 0
    LoH_next = x.LoH 
    PH2=0.
if h2
    if (Pnl - Pbt > 1e-3)
        PH2 = min(Pfc_max, max(Pfc_min, Pnl - Pbt))
        LoH_next = x.LoH - PH2 * fc.consumption_slope * dt
        if (PH2>1e-3)
            δ_next = 1
        end

    elseif (Pnl - Pbt <= Pel_min + 1e-3)
        PH2 = max(Pel_max, Pnl - Pbt)
        LoH_next = x.LoH - PH2 / el.consumption_slope * dt
        
        if (PH2<-1e-3)
            δ_next = -1
        end

    end
end

    #battery dynamic 
    E_bt_next = max(0.0, min(x.Ebatt - (Pbt + bt.loss_factor * abs(Pbt)) * dt, bt.energy_rated))
    x_next = State(Pnl_next, LoH_next, E_bt_next, δ_next)
    Pshed = Pnl - Pbt - PH2

    return x_next, Pshed,PH2

end


"""
    CRF(i::Float64,T)

TBW
"""
function CRF(i::Float64, T)
    if i != 0.0
        a = (1 + i)^T
        return i * a / (a - 1)
    else
        return 1 / T
    end
end
CRF(0.05, 25.0)
CRFproj(T::Float64) = CRF(mg.project.discount_rate, T)


function cost_to_go(pen,Pshed,Ph2,Pbt,δ,fc::ProductionUnit,el::ProductionUnit,bt::Battery,d_rt,d_st)
    c=0
    c+= pen * max(0.0, Pshed)
    if Ph2> ( 10e-12)
            c += (d_rt/0.1)*(fc.power_rated*fc.investment_price)
        if δ !=1
            c += (d_st/0.1)*(fc.power_rated*fc.investment_price)
        end
    elseif (Ph2<  -10e-12)
         c += (d_rt/0.1)*(el.power_rated*el.investment_price)
        if δ !=-1
            c += (d_st/0.1)*(el.power_rated*el.investment_price)
        end
    end
    if Pbt<=-10e-12 || Pbt>=10e-12
        c+=(abs(Pbt)*bt.investment_price)/(2*bt.lifetime_cycles)
    end
    return c
end



function DP_jopt(K, pen,Pnl,mg,n,terms=zeros(Float32,n,n,3),d_rt=deg_ratio_rt,d_st=deg_ratio_st)

    el=mg.electrolyzer[1]
    fc= mg.dispatchables.fuel_cell[1]
    bt = mg.storage
    hytank = mg.tanks.h2Tank
    dt = mg.project.timestep
   
    nEbt =n
    nloh =n
   
    Ebt_grid = range(bt.energy_rated * bt.SoC_min, bt.energy_rated * bt.SoC_max, nEbt)
    LoH_grid = range(hytank.capacity * hytank.min_filling_ratio, hytank.capacity * hytank.max_filling_ratio, nloh)
    δ_grid =    range(-1,1,3)

    

    status=zeros(Bool,nloh,nEbt,3,K)
    IBS = BSpline(Linear())

    Uopt=zeros(Float32,nloh,nEbt,3,K)
    Jopt = zeros(Float32,nloh, nEbt,3, K + 1)
    Jopt[:,:,:,end].=terms
    # Policy over time
    Pbt_grid = zeros(Float64,nthreads(), 200)

  
    @inbounds for k = K:-1:1
       
       
        Jopt_next = Interpolations.scale(interpolate!(selectdim(Jopt, ndims(Jopt), k + 1), IBS), LoH_grid, Ebt_grid, δ_grid)

        @inbounds  @threads for loh = 1:nloh

            @inbounds for ebt = 1:nEbt,δ =1:3
                st=true
                xk = State(Pnl[k], LoH_grid[loh], Ebt_grid[ebt], δ_grid[δ])

                nu = u_range!(selectdim(Pbt_grid, 1, threadid()), xk, mg, 25, 30, 30,30) #peut changer de taille à régler
                
                #CREATE UGRID
                Jk_xu_min = Inf
                u_opt = Pbt_grid[threadid(), 1]


                @inbounds for u_i = 1:nu  #gérer les situations où il n'y pas de u
                    uk = Pbt_grid[threadid(), u_i]
                    Jk_xu = 0.0


                    x_next, Pshed, PH2 = dynamic(xk, uk, 0.0, mg,true)

                               
                    Jk_xu = Jopt_next( x_next.LoH, x_next.Ebatt, x_next.δ) + cost_to_go(pen,Pshed,PH2,uk,xk.δ,fc,el,bt,d_rt,d_st)
                     
                    
                    if (Jk_xu < Jk_xu_min)
                        u_opt = uk
                        Jk_xu_min = Jk_xu
                        st=true
                    end
                    
                    if xk.Pnl<0.0 && xk.Pnl<uk<=0.0
                    
                    Jk_xu = 0.0
                    x_next, Pshed, PH2 = dynamic(xk, uk, 0.0, mg,false)
                
                    Jk_xu = Jopt_next( x_next.LoH, x_next.Ebatt, x_next.δ) + cost_to_go(pen,Pshed,PH2,uk,xk.δ,fc,el,bt,d_rt,d_st)
                       
                                                 
                        if (Jk_xu < Jk_xu_min)
                            u_opt = uk
                            ph_opt=PH2
                            Jk_xu_min = Jk_xu
                            st=false
                        end
                    end
                    
                end #each control


                Jopt[loh, ebt, δ, k] = Jk_xu_min
                status[loh,ebt,δ,k]=st
                Uopt[loh,ebt,δ,k]=u_opt
            end # each state
        end
        #      

    end #each instant


    return Jopt,Uopt,status

end

function Dp_simu(Jopt, n, pen, mg1,Pnl::Vector{Float64},d_rt::Float64=Float64(deg_ratio_rt),d_st::Float64=Float64(deg_ratio_st),data=data)
   
   el=mg1.electrolyzer[1]
    fc= mg1.dispatchables.fuel_cell[1]
    bt = mg1.storage 
    hytank = mg1.tanks.h2Tank
    Pren = zeros(n)
    Pren .= production(mg1.nondispatchables[1]) .+ production(mg1.nondispatchables[2])
    Pbt = zeros(n)
    Pel = zeros(n)
    Pfc = zeros(n)
    Ebt = zeros(n + 1)
    Loh = zeros(n + 1)
    Lof = zeros(n + 1)
    Pgen = zeros(n)
    Phb = zeros(n)
    Pshed = zeros(n)
    Pdump = zeros(n)
    Pspill = zeros(n)
   
    IBS = BSpline(Linear())
    δ=0
    Ebt[1] = 0.
    Loh[1] = hytank.ini_filling_ratio * hytank.capacity
    nEbt = size(Jopt)[2]
    
    nloh = size(Jopt)[1]
    
    Ebt_grid = range(bt.energy_rated * bt.SoC_min, bt.energy_rated * bt.SoC_max, nEbt)
  

   
    LoH_grid = range(hytank.capacity * hytank.min_filling_ratio, hytank.capacity * hytank.max_filling_ratio, nloh)
    δ_grid = range(-1,1,3)
    
    Pbt_grid = zeros(100)
    st=true
   
    for k = 1:n
         
        J_interp = Interpolations.extrapolate(Interpolations.scale(Interpolations.interpolate!(selectdim(Jopt, ndims(Jopt), k + 1), IBS), LoH_grid, Ebt_grid, δ_grid), Line())

        xk = State(Pnl[k], Loh[k], Ebt[k], δ)
      
        nu = u_range!(Pbt_grid, xk, mg1, 5, 30, 30,30)
       
        
        Jk_xu_min = Inf
        u_opt = 0.0
        ph_opt = 0.0

        @inbounds for u_i = 1:nu  #gérer les situations où il n'y pas de u
            uk = Pbt_grid[u_i]
            Jk_xu = 0.0

            x_next, Ps, Ph2 = dynamic(xk, uk, 0.0, mg1,true)

                          
            Jk_xu = J_interp( x_next.LoH, x_next.Ebatt, x_next.δ) + cost_to_go(pen,Ps,Ph2,uk,xk.δ,fc,el,bt,d_rt,d_st)
                
            if (Jk_xu < Jk_xu_min)
                u_opt = uk
                Jk_xu_min = Jk_xu
                ph_opt = Ph2
                st=true
            end
            if xk.Pnl<0.0 && xk.Pnl<uk<=0.0
                Jk_xu = 0.0
                x_next, Ps, Ph2 = dynamic(xk, uk, 0.0, mg1,false)                     
                Jk_xu = J_interp( x_next.LoH, x_next.Ebatt, x_next.δ) + cost_to_go(pen,Ps,Ph2,uk,xk.δ,fc,el,bt,d_rt,d_st)

                if (Jk_xu < Jk_xu_min)
                    u_opt = uk
                    Jk_xu_min = Jk_xu
                    ph_opt = Ph2
                    st=false
                end
                
            end

        end #each control
        x_next, Ps, Ph2 = dynamic(xk, u_opt, 0.0, mg1,st)
        Pbt[k] = u_opt
        Pel[k] = ifelse(Ph2 > 0.0, 0.0, -Ph2)
        Pfc[k] = ifelse(Ph2 > 0.0, Ph2, 0.0)
        Ebt[k+1] = x_next.Ebatt
        Loh[k+1] = x_next.LoH
        Pspill[k] = ifelse(Ps > 0.0, 0.0, -Ps)
        Pshed[k] = ifelse(Ps > 0.0, Ps, 0.0)
         δ=x_next.δ

    end
    traj = OperationTraj(Pnl, Pshed, Pren, Pgen, Pfc, Pel, Phb, Ebt, Pbt, Loh, Lof, Pspill, Pdump)
    stats = aggregation(mg1, traj)
    # Eval the microgrid costs
    costs = economics(mg1, stats)

    return traj, stats, costs

end


function sdp_simu(Jopt, n, pen, mg1, Pnl_cate, Pnl_prob,Pnl,d_rt=deg_ratio_rt,d_st=deg_ratio_st;data=data)
   
   
    bt = mg1.storage
    el = mg1.electrolyzer[1]
    fc = mg1.dispatchables.fuel_cell[1]
    hytank = mg1.tanks.h2Tank
    dt = mg1.project.timestep
    Pren = zeros(n)
    Pren = Float64.(production(mg1.nondispatchables[1]) .+ production(mg1.nondispatchables[2]))

    Pbt = zeros(n)
    Pel = zeros(n)
    Pfc = zeros(n)
    Ebt = zeros( n+ 1)
   
    Loh = zeros(n + 1)
    Lof = zeros(n + 1)
    Pgen = zeros(n)
    Phb = zeros(n)
    Pshed = zeros(n)
    Pdump = zeros(n)
    Pspill = zeros(n)
    elsim= zeros(Bool,n)
    IBS = BSpline(Linear())
    δ=0
    Ebt[1] = 0.00
    Loh[1] = hytank.ini_filling_ratio * hytank.capacity
    nEbt = size(Jopt)[3]
    nPnl = size(Jopt)[1]
    nloh = size(Jopt)[2]
    

   
    Ebt_grid = range(bt.energy_rated * bt.SoC_min, bt.energy_rated * bt.SoC_max, nEbt)
    Pnl_grid = zeros( 12, 24, nPnl)
    n_cat = length(Pnl_cate[1, 1, :]) - 1
    

    for i = 1:12, j = 1:24
        Pnl_grid[i, j, :] = range(Pnl_cate[i, j, 1], Pnl_cate[i, j, end], nPnl)
    end

    LoH_grid = range(hytank.capacity * hytank.min_filling_ratio, hytank.capacity * hytank.max_filling_ratio, nloh)
    δ_grid = range(-1,1,3)
    Pbt_grid = zeros(200)

    for k = 1:n
        status=true
        if k < n
            time_next = [Float32(data.Hour[k+1]), Float32(data.Day[k+1]), Float32(data.Month[k+1])]

        else
            time_next = [0.0f0, 1, 1]
        end

        time = [Float32(data.Hour[k]), Float32(data.Day[k]), Float32(data.Month[k])]
        m = Int(time[3])
        h = Int(time[1])
        m_next = Int(time_next[3])
        h_next = Int(time_next[1])


        J_interp = Interpolations.extrapolate(Interpolations.scale(Interpolations.interpolate!(selectdim(Jopt, ndims(Jopt), k + 1), IBS), range(Pnl_cate[m_next, h_next+1, 1], Pnl_cate[m_next, h_next+1, end], nPnl),
                LoH_grid, Ebt_grid, δ_grid), Line())

        xk = State(Pnl[k], Float32(Loh[k]), Float32(Ebt[k]),Int32(δ))
         
      
        cat = Int(div(xk.Pnl - Pnl_cate[m, h+1, 1], Pnl_cate[m, h+1, 2] - Pnl_cate[m, h+1, 1]) + 1)

        if cat > 16
            cat = 16
        end
        
        if cat < 1
            cat = 1
        end
        
      #  @assert cat >= 1 && cat <= 16 "error $cat, $(xk.Pnl),  $(h+1), $m, $(Pnl_cate[m,h+1,1]), $(xk.Pnl-Pnl_cate[m,h+1,1]), $(Pnl_cate[m,h+1,2]-Pnl_cate[m,h+1,1]))"
        # nu = u_range!(Pbt_grid, xk,fc,el,hytank,bt,dt, 5, 49, 49,49)
        #  nu_bt= Int(ceil((umax.P_bt-umin.P_bt)/dbt)) + 1
        #  nu_h2= Int(ceil((umax.P_H2-umin.P_H2)/dh2)) + 1
        nu = u_range!(Pbt_grid, xk,mg1,5,49,49,49)



        #CREATE UGRID
        Jk_xu_min = Inf
        u_opt = 0.00
        ph_opt = 0.0

        @inbounds for u_i = 1:nu  #gérer les situations où il n'y pas de u
            uk = Pbt_grid[u_i]
            Jk_xu = 0.0
            x_next, Ps, Ph2 = dynamic(xk, uk, 0.00,mg1,true)

            @fastmath for iw = 1:n_cat # for each uncertainty value  
                if Pnl_prob[m, h+1, iw, cat] != 0.0f0
                   
                    Jk_xu += (J_interp(Pnl_cate[m_next, h_next+1, iw], x_next.LoH, x_next.Ebatt, x_next.δ)+J_interp(Pnl_cate[m_next, h_next+1, iw+1], x_next.LoH, x_next.Ebatt, x_next.δ)) * Pnl_prob[m, h+1, iw, cat]/2
        
                end
            end # each uncertainty

            #   @assert Jk_xu=0.0f0!=0 " cout nul"
          Jk_xu += cost_to_go(pen,Ps,Ph2,uk,xk.δ,fc,el,bt,d_rt,d_st)
            if (Jk_xu <= Jk_xu_min)
                u_opt = uk
                Jk_xu_min = Jk_xu
                ph_opt = Ph2
                status=true
            end
            if xk.Pnl<0.0f0 && xk.Pnl<uk<=0.0f0
            
                Jk_xu = 0.0
                x_next, Ps, Ph2 = dynamic(xk, uk, 0.00,mg1,false)
                @fastmath for iw = 1:n_cat # for each uncertainty value  
                    if Pnl_prob[m, h+1, iw, cat] != 0.00
                    
                        Jk_xu += (J_interp(Pnl_cate[m_next, h_next+1, iw], x_next.LoH, x_next.Ebatt, x_next.δ)+J_interp(Pnl_cate[m_next, h_next+1, iw+1], x_next.LoH, x_next.Ebatt, x_next.δ)) * Pnl_prob[m, h+1, iw, cat]/2
            
                    end
                 end # each uncertainty
                Jk_xu += cost_to_go(pen,Ps,Ph2,uk,xk.δ,fc,el,bt,d_rt,d_st)
                if (Jk_xu < Jk_xu_min)
                u_opt = uk
                Jk_xu_min = Jk_xu
                ph_opt = Ph2
                status=false
                end
            end

        end #each control
        
     
        x_next, Ps, Ph2 = dynamic(xk, u_opt, 0.0, mg1,status)
        Pbt[k] = u_opt
        Pel[k] = ifelse(Ph2 > 0.0, 0.0, -Ph2)
        Pfc[k] = ifelse(Ph2 > 0.0, Ph2, 0.0)
        Ebt[k+1] = x_next.Ebatt
        Loh[k+1] = x_next.LoH
        Pspill[k] = ifelse(Ps > 0.0, 0.0, -Ps)
        Pshed[k] = ifelse(Ps > 0.0, Ps, 0.0)
        δ=x_next.δ
        elsim[k]=status
       
        


    end
    traj = OperationTraj(Pnl,Pshed, Pren, Pgen, Pfc, Pel, Phb, Ebt, Pbt, Loh, Lof, Pspill, Pdump)
    
    stats = aggregation(mg1, traj)
    # Eval the microgrid costs
    costs = economics(mg1, stats)

    return traj, stats, costs,elsim
end


function sdp_simu_mod(Jopt, n, pen, mg1, Pnl_cate, Pnl_prob,Pnl,d_rt=deg_ratio_rt,d_st=deg_ratio_st;data=data)
   
   
     bt = mg1.storage
    el = mg1.electrolyzer[1]
    fc = mg1.dispatchables.fuel_cell[1]
    hytank = mg1.tanks.h2Tank
    dt = mg1.project.timestep
    Pren = zeros(n)
    Pren = Float64.(production(mg1.nondispatchables[1]) .+ production(mg1.nondispatchables[2]))

    Pbt = zeros(n)
    Pel = zeros(n)
    Pfc = zeros(n)
    Ebt = zeros( n+ 1)
   
    Loh = zeros(n + 1)
    Lof = zeros(n + 1)
    Pgen = zeros(n)
    Phb = zeros(n)
    Pshed = zeros(n)
    Pdump = zeros(n)
    Pspill = zeros(n)
    elsim= zeros(Bool,n)
    IBS = BSpline(Linear())
    δ=0
    Ebt[1] = 0.00
    Loh[1] = hytank.ini_filling_ratio * hytank.capacity
    nEbt = size(Jopt)[3]
    nPnl = size(Jopt)[1]
    nloh = size(Jopt)[2]
    
    
    us=zeros(Int8,8760)
    mod=Int8(0)
    Ebt_grid = range(bt.energy_rated * bt.SoC_min, bt.energy_rated * bt.SoC_max, nEbt)
    Pnl_grid = zeros(Float32, 12, 24, nPnl)
    n_cat = length(Pnl_cate[1, 1, :]) - 1
    Pel_min, Pfc_min = -el.power_rated * el.minimum_load_ratio, fc.power_rated * fc.minimum_load_ratio
 
    ϵ=0.0010
    for i = 1:12, j = 1:24
        Pnl_grid[i, j, :] = range(Pnl_cate[i, j, 1], Pnl_cate[i, j, end], nPnl)
    end

    LoH_grid = range(hytank.capacity * hytank.min_filling_ratio, hytank.capacity * hytank.max_filling_ratio, nloh)
    δ_grid = range(-1,1,3)
    Pbt_grid = zeros(50)

    for k = 1:n
        status=true
        if k < n
            time_next = [Float32(data.Hour[k+1]), Float32(data.Day[k+1]), Float32(data.Month[k+1])]

        else
            time_next = [0.0f0, 1, 1]
        end

        time = [Float32(data.Hour[k]), Float32(data.Day[k]), Float32(data.Month[k])]
        m = Int(time[3])
        h = Int(time[1])
        m_next = Int(time_next[3])
        h_next = Int(time_next[1])


        J_interp = Interpolations.extrapolate(Interpolations.scale(Interpolations.interpolate!(selectdim(Jopt, ndims(Jopt), k + 1), IBS), range(Pnl_cate[m_next, h_next+1, 1], Pnl_cate[m_next, h_next+1, end], nPnl),
                LoH_grid, Ebt_grid, δ_grid), Line())

        xk = State(Pnl[k], Float32(Loh[k]), Float32(Ebt[k]),Int32(δ))
         
        Pel_max = ifelse((xk.LoH - hytank.capacity * hytank.max_filling_ratio) * el.consumption_slope / dt > Pel_min, 0.0f0, max((xk.LoH- hytank.capacity * hytank.max_filling_ratio) * el.consumption_slope / dt, -el.power_rated))
         Pfc_max = ifelse((xk.LoH- hytank.capacity * hytank.min_filling_ratio) / (fc.consumption_slope * dt) < Pfc_min, 0.0f0, min((xk.LoH - hytank.capacity * hytank.min_filling_ratio) / (fc.consumption_slope * dt), fc.power_rated))
        cat = Int(div(xk.Pnl - Pnl_cate[m, h+1, 1], Pnl_cate[m, h+1, 2] - Pnl_cate[m, h+1, 1]) + 1)

        if cat > 16
            cat = 16
        end
        
        if cat < 1
            cat = 1
        end
        
      #  @assert cat >= 1 && cat <= 16 "error $cat, $(xk.Pnl),  $(h+1), $m, $(Pnl_cate[m,h+1,1]), $(xk.Pnl-Pnl_cate[m,h+1,1]), $(Pnl_cate[m,h+1,2]-Pnl_cate[m,h+1,1]))"
        # nu = u_range!(Pbt_grid, xk,fc,el,hytank,bt,dt, 5, 49, 49,49)
        #  nu_bt= Int(ceil((umax.P_bt-umin.P_bt)/dbt)) + 1
        #  nu_h2= Int(ceil((umax.P_H2-umin.P_H2)/dh2)) + 1
        nu = u_range_mod!(Pbt_grid, xk,mg1)



        #CREATE UGRID
        Jk_xu_min = Inf32
        u_opt = 0.0f0
        ph_opt = 0.0f0

        @inbounds for u_i = 1:nu  #gérer les situations où il n'y pas de u
            uk = Pbt_grid[u_i]
            Jk_xu = 0.0f0
             x_next, Ps, Ph2 = dynamic(xk, uk, 0.00,mg1,true)

            @fastmath for iw = 1:n_cat # for each uncertainty value  
                if Pnl_prob[m, h+1, iw, cat] != 0.0f0
                   
                    Jk_xu += (J_interp(Pnl_cate[m_next, h_next+1, iw], x_next.LoH, x_next.Ebatt, x_next.δ)+J_interp(Pnl_cate[m_next, h_next+1, iw+1], x_next.LoH, x_next.Ebatt, x_next.δ)) * Pnl_prob[m, h+1, iw, cat]/2
        
                end
            end # each uncertainty

            #   @assert Jk_xu=0.0f0!=0 " cout nul"
           Jk_xu += cost_to_go(pen,Ps,Ph2,uk,xk.δ,fc,el,bt,d_rt,d_st)
            if (Jk_xu <= Jk_xu_min)
                u_opt = uk
                Jk_xu_min = Jk_xu
                ph_opt = Ph2
                status=true
                mod=Int8(0)
            end
            if (u_i==nu && xk.Pnl<0.0f0 && uk>xk.Pnl) 
            
                Jk_xu = 0.0f0
                x_next, Ps, Ph2 = dynamic(xk, uk, 0.00,mg1,false)
                @fastmath for iw = 1:n_cat # for each uncertainty value  
                    if Pnl_prob[m, h+1, iw, cat] != 0.0f0
                    
                       Jk_xu += (J_interp(Pnl_cate[m_next, h_next+1, iw], x_next.LoH, x_next.Ebatt, x_next.δ)+J_interp(Pnl_cate[m_next, h_next+1, iw+1], x_next.LoH, x_next.Ebatt, x_next.δ)) * Pnl_prob[m, h+1, iw, cat]/2
            
                    end
                 end # each uncertainty
                Jk_xu += cost_to_go(pen,Ps,Ph2,uk,xk.δ,fc,el,bt,d_rt,d_st)
                if (Jk_xu < Jk_xu_min)
                    u_opt = uk
                    Jk_xu_min = Jk_xu
                    ph_opt = Ph2
                    mod=Int8(1)                
                    status=false
                end
            end

        end #each control
        if mod==Int8(0)
            if isapprox(u_opt,Pbt_grid[nu];atol=ϵ)
                if abs(u_opt +ph_opt)< abs(xk.Pnl) - 0.001f0 && ( Pel_max-1.0f0<=ph_opt<=Pel_max+1.0f0 || Pfc_max-1.0f0<=ph_opt<=Pfc_max+1.0f0)
                    mod=Int8(4)
                else
                    mod=Int8(2)
                end
            elseif isapprox(u_opt,Pbt_grid[nu-1];atol=ϵ)
                mod=Int8(4)
            elseif Pel_min -1.0f0 <=ph_opt<=Pel_min +1.0f0
                    mod=Int8(3)
            elseif Pfc_min - 1.0f0 <=ph_opt<=Pfc_min +1.0f0 
                mod=Int8(5)
            elseif Pel_max-1.0f0 <= ph_opt<=Pel_max +1.0f0
                mod=Int8(6)
                
            elseif Pfc_max-1.0f0 <= ph_opt<=Pfc_max +1.0f0
                mod=Int8(7)
                
            end
        end
        
     
        x_next, Ps, Ph2 = dynamic(xk, u_opt, 0.0, mg1,status)
        us[k]=mod
        Pbt[k] = u_opt
        Pel[k] = ifelse(Ph2 > 0.0, 0.0, -Ph2)
        Pfc[k] = ifelse(Ph2 > 0.0, Ph2, 0.0)
        Ebt[k+1] = x_next.Ebatt
        Loh[k+1] = x_next.LoH
        Pspill[k] = ifelse(Ps > 0.0, 0.0, -Ps)
        Pshed[k] = ifelse(Ps > 0.0, Ps, 0.0)
        δ=x_next.δ
        elsim[k]=status
       
        
    end
    traj = OperationTraj(Pnl,Pshed, Pren, Pgen, Pfc, Pel, Phb, Ebt, Pbt, Loh, Lof, Pspill, Pdump)
    stats = aggregation(mg1, traj)
    # Eval the microgrid costs
    costs = economics(mg1, stats)

    return traj, stats, costs,us
end
