# Load Microgrid prior using this file
using Interpolations, Base.Threads, LinearAlgebra, Base.Iterators, Distributions,FreqTables,StatsBase
using Microgrids

# Structure describing the state of the Microgrid
struct State
    Pnl::Float32
    LoH::Float32
    Ebatt::Float32
    δ::Int32
    # Custom constructor
    function State(x::Float32, y::Float32,s::Float32,z::Int32)
        return new(x, y,s,z)  # No allocations, GPU-safe
    end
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
function bt_bounds(x, bt,dt)
   
       
        Pdis_max = min((x.Ebatt - bt.energy_rated * bt.SoC_min) / ((1.0f0 + bt.loss_factor) * dt), bt.energy_rated * bt.discharge_rate)
        Pcha_max = max((x.Ebatt - bt.energy_rated * bt.SoC_max) / ((1.0f0 - bt.loss_factor) * dt), -bt.energy_rated * bt.charge_rate)

    return Pcha_max, Pdis_max
end



"""
    h2_bounds( x::State,mg::Microgrid)

TBW
"""
function h2_bounds(x, fc,el,hytank,dt)

    
    Pel_min, Pfc_min = -el.power_rated * el.minimum_load_ratio, fc.power_rated * fc.minimum_load_ratio

   
    Pel_max = ifelse((x.LoH - hytank.capacity * hytank.max_filling_ratio) * el.consumption_slope / dt > Pel_min, 0.0f0, max((x.LoH- hytank.capacity * hytank.max_filling_ratio) * el.consumption_slope / dt, -el.power_rated))
 

   
    Pfc_max = ifelse((x.LoH- hytank.capacity * hytank.min_filling_ratio) / (fc.consumption_slope * dt) < Pfc_min, 0.0f0, min((x.LoH - hytank.capacity * hytank.min_filling_ratio) / (fc.consumption_slope * dt), fc.power_rated))
    
    Pel_min=ifelse(Pel_min>=Pel_max,Pel_min,Pel_max)
    Pfc_min=ifelse(Pfc_min<=Pfc_max,Pfc_min,Pfc_max)
    #Pel_min=max(Pel_min,Pel_max)
    #Pfc_min= min(Pfc_min,Pfc_max)
    #return Pel_max, Pfc_max, max(Pel_min,Pel_max), min(Pfc_min,Pfc_max)
    return Pel_max, Pfc_max,Pel_min, Pfc_min
    
end

function u_bounds(x, fc,el,hytank,bt,dt)
   #pel_min et max sont négatifs
    Pel_max, Pfc_max,Pel_min,Pfc_min = h2_bounds(x, fc,el,hytank,dt)
    Pbt_min, Pbt_max = bt_bounds(x, bt,dt)
   
    if x.Pnl >= 0.0f0
        umax = min(Pbt_max, x.Pnl-(Pel_max))
        umin = max(Pbt_min,min(x.Pnl-Pfc_max,Pbt_max))
    else
        #umax = min(max(x.Pnl-(Pel_max),Pbt_min),Pbt_max)
        umax = min(max(x.Pnl-(Pel_max),0.0f0),Pbt_max)
        umin = max(Pbt_min, x.Pnl- Pfc_max)
    end
    

    return umin,umax
end

function u_bounds_all(x, fc,el,hytank,bt,dt)
   #pel_min et max sont négatifs
    Pel_max, Pfc_max,Pel_min,Pfc_min = h2_bounds(x, fc,el,hytank,dt)
    Pbt_min, Pbt_max = bt_bounds(x, bt,dt)

    if x.Pnl >= 0.0f0
        umax = min(Pbt_max, x.Pnl+abs(Pel_max))
        umin = max(Pbt_min,min(x.Pnl-Pfc_max,Pbt_max))
    else
         # umax = min(max(x.Pnl-(Pel_max),Pbt_min),Pbt_max)
        umax = min(max(x.Pnl-(Pel_max),0.0f0),Pbt_max)
        umin = max(Pbt_min, x.Pnl- Pfc_max)
    end

    return umin,umax,max(0.0f0,Pel_min),max(0.0f0,Pfc_min)
end




function u_range!(u_range, x, fc,el,hytank,bt, dt,step=100, db=10, da=10,dc=10)
   
    umin,umax = u_bounds(x, fc,el,hytank,bt,dt)
    Pel_max,Pfc_max,Pel_min,Pfc_min=h2_bounds(x,fc,el,hytank,dt)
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
            
            na = min(Int(div(-umin, step) + 2), da)
                
            for i = 0:na-1
                u_range[i+1] = umin + (i * (-umin)) / (na - 1)
            end
            nu+=na
            if p1<0.0f0
                 u_range[nu+1]=p1
                 nu+=1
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
        
        nu=min(Int(div(umax-umin,step)+2),da+db+dc)
        for i=1:nu
            u_range[i] = umin + (i-1)*((umax-umin)/(nu-1))
        end
        nu+=1
        u_range[nu]=0.0f0
        if umin<p2<umax
            nu+=1
            u_range[nu]=p2
        end
        if umin<Pnl<umax
            nu+=1
            u_range[nu]=Pnl
        end
         if umin<p1<umax
            nu+=1
            u_range[nu]=p1
        end
       
    end

    return nu
end


"""
    dynamic(x::State,Pbt::Float32,w::Float32,time_next::Vector{Float32},rep_days::Array{Float32, 2},rep_days_dev::Array{Float32, 2},mg)

TBW
"""
function dynamic(x, Pbt,Pnl_next, fc,el,hytank,bt,dt,h2=true)

    # next net load submit to the uncertainty
    Pel_max, Pfc_max, Pel_min, Pfc_min = h2_bounds(x, fc,el,hytank,dt)
    #level of hydrogen update 
    Pnl = x.Pnl

    δ_next = 0
    LoH_next = x.LoH 
    PH2=0.0f0
    if h2
        if (Pnl - Pbt > 1e-3)
            PH2 = min(Pfc_max, max(Pfc_min, Pnl - Pbt))
            LoH_next = x.LoH - PH2 * fc.consumption_slope * dt
            if (PH2> Pfc_min- 1e-3)
                δ_next = 1
            end

        elseif (Pnl - Pbt <= Pel_min + 1e-3)
            PH2 = max(Pel_max, Pnl - Pbt)
            LoH_next = x.LoH - PH2 / el.consumption_slope * dt
            
            if (PH2< Pel_min + 1e-3)
                δ_next = -1
            end

        end
    end
    #battery dynamic 
    E_bt_next = max(0.0f0, min(x.Ebatt - (Pbt + bt.loss_factor * abs(Pbt)) * dt, bt.energy_rated))
    Pshed = Pnl - Pbt - PH2

    return Float32(LoH_next), Float32(E_bt_next), δ_next, Float32(Pshed),Float32(PH2)

end


function cost_to_go(pen::Float32,Pshed,Ph2,Pbt,δ,fc,el,bt,d_rt=deg_ratio_rt,d_st=deg_ratio_st,Eol=0.10f0)
   
    c=0.f0
    c+= pen * max(0.0f0, Pshed)
    if Ph2> ( 0.1f0)
            c += (d_rt/Eol)*(fc.power_rated*fc.investment_price)
        if δ !=1
            c += (d_st/Eol)*(fc.power_rated*fc.investment_price)
        end
    elseif (Ph2< -0.1f0)
         c += (d_rt/Eol)*(el.power_rated*el.investment_price)
        if δ !=-1
            c += (d_st/Eol)*(el.power_rated*el.investment_price)
        end
    end
    if Pbt<=-1e-3 || Pbt>=1e-3
        c+=(abs(Pbt)*bt.investment_price)/(Int32(2)*bt.lifetime_cycles)
    end
    return c
end




