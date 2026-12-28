function trajectory_fixture(path; ramp=false, grid=4)
    open(path*".1.trajectory.csv","w") do f
        println(f,"source,units,nx,ny,fx_mm,fy_mm,fz_mm,dwell_us,rate,origin")
        if ramp
            println(f,"trapezoid,cycles/m,4,4,40,40,5,2,1000000,0")
            println(f,"profile,angle_rad\n1,0\n2,$(pi/2)")
        else
            println(f,"nominal,cycles/m,$grid,$grid,$(10grid),$(10grid),5,2,0,0")
            println(f,"profile,sample,kx,ky")
            for p in 1:2, (i,r) in enumerate((0,2,5,9))
                println(f,"$p,$i,$(p==1 ? r : 0),$(p==2 ? r : 0)")
            end
        end
    end
end
