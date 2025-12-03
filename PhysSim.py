import pygame
import numpy
import math
pygame.init()
"""
Simulation of VSEPR Theory / Basic Physics Engine
Essentially we have a central proton which to which is attached
many massless extensible springs with zero relaxed length that 
obey hookes law. These strings have electrons attached to them
We simulate the motion of these electrons and some other cool features
"""
#STEP 1; INITIALIZATION OF VARIABLES, STRUCTURES, CONSTANTS
#begin with prompting for num atoms
num_electrons_str=input("Enter the number of electrons (1-5): ")
try:
    num_electrons = int(num_electrons_str)
    if num_electrons<1:
        num_electrons=1
    elif num_electrons > 5:
        num_electrons=5
except ValueError:
    #if input is string or invalid in someway, default to 3
    num_electrons=3
#Initialize screen
WIDTH, HEIGHT = 800, 600
screen = pygame.display.set_mode((WIDTH, HEIGHT))
pygame.display.set_caption("VSEPR 2D SIMULATION")
#Initialize Colors
BLACK = (0,0,0)
WHITE = (255,255,255)
RED = (255,0,0)
BLUE = (0,0,255)
#For aesthetic purposes, we introduce glows
GLOW_YELLOW = (255,245,200)
GLOW_BLUE = (150,150,255)
GREEN = (0,200,0)
#____
#Constants, all are adjusted; doesn't really matter exact value
K_COULOMB=5000 #Coulomb's constant scaled
K_SPRING=0.1 #Hooke's law for spring
FRICTION = 0.99 #Damping factor
TIME_STEP=0.1
#The choice of time step is crucial. After testing, we find that
#a high time step results in energy growing to infinity while a low
#time step results in energy falling to 0. A good timestep seems to be
#around 0.8 where total energy oscillates. For a more "fun"/interesting sim,
#use a time step of around 1
B_FIELD = 2.0 #Magnetic field constant
#Radii of particles, we simulate collisions as elastic 
RADIUS_NEG=4
RADIUS_POS=6
MAX_TRAIL_LENGTH=80 #trail for aesthetic purposes
#Initialize central positive charge, define a dictionary as follows:
central_charge = {
    "pos": [WIDTH // 2, HEIGHT // 2],
    "charge": 1
    #Since pos of charge is center of its size, note we use floored division
    #as it is a good approximation and makes drawing pixels easier
}
#_______
#We now construct the negative charges in a cirular arrangement
#The angular displacement is simply 2*PI/n, where n is the num of electrons
#_______
negative_charges=[]
angle_step = 2*math.pi/num_electrons
for i in range(num_electrons):
    angle = i * angle_step
    x = WIDTH // 2 + 100*math.cos(angle)
    y = HEIGHT // 2 + 100*math.sin(angle)
    #finds x and y coor of ith electron
    negative_charges.append({
        "pos": [x,y],
        "vel": [0,0],
        "charge": -1,
        "color": BLUE,
        "trail": []
    })
#We implement the user dragging feature
dragging_index = None #which charge is being dragged
last_mouse_pos = (0,0) #pos of mouse
#__________
#STEP 2: HELPER FUNCTIONS
#__________
def distance(x1, y1, x2, y2):
    #Pyth Theorom
    return math.sqrt((x2-x1)**2+(y2-y1)**2)
def elastic_collision_2d(p1, v1, p2, v2):
    #elastic collision function, if positions are equal
    #p=[x,y], v=[vx,vy]
    x1,y1=p1
    x2,y2=p2
    vx1,vy1=v1
    vx2,vy2=v2
    dx = x1-x2
    dy = y1-y2
    dist_sq=dx**2+dy**2
    if dist_sq==0:
        #we have an exact overlap
        return v1, v2
    dvx=vx1-vx2
    dvy=vy1-vy2
    #we take dot product of displacement and velocity
    dot = dvx*dx+dvy*dy
    factor = dot / dist_sq
    v1x_new = vx1 - factor*dx
    v1y_new = vy1 - factor*dy
    v2x_new = vx2 + factor*dx
    v2y_new = vy2 + factor*dy
    return [v1x_new,v1y_new], [v2x_new, v2y_new]
    
#reflect v function
def reflect_velocity(v, normal):
    vx, vy = v
    nx, ny = normal
    dot = vx * nx + vy * ny
    vx_new = vx -2 * dot * nx
    vy_new = vy - 2 * dot * ny
    return [vx_new, vy_new]
#we now find the total energy in the system
def compute_energy(charges):
    #let each charge have mass 1 for simplicity
    total_kinetic = 0.0
    total_potential = 0.0
    for ch in charges:
        vx,vy = ch["vel"]
        speed_sq=vx*vx+vy*vy
        total_kinetic += 0.5*speed_sq #mass=1
    #potential energy is the pairwise sum of all electric potential
    # plus the sum of all spring potential
    cx, cy = central_charge["pos"]
    qc = central_charge["charge"]
    #finds potential between center and all negative
    for ch in charges:
        x,y=ch["pos"]
        qn=ch["charge"]
        dx = x - cx
        dy = y - cy
        r=math.sqrt(dx*dx+dy*dy) or 1e-9 #account for divide by 0 error
        coulomb_u = K_COULOMB*qc*qn/r
        spring_u=0.5*K_SPRING*r*r
        total_potential+=coulomb_u+spring_u
    #finds pairwise electron potentials
    n = len(charges)
    for i in range(n):
        for j in range(i+1,n):
            x1,y1=charges[i]["pos"]
            x2,y2=charges[j]["pos"]
            q1=charges[i]["charge"]
            q2=charges[j]["charge"]
            dx=x1-x2
            dy=y1-y2
            r=math.sqrt(dx*dx+dy*dy) or 1e-9 #again account for dividing by 0
            coulomb_u=K_COULOMB*q1*q2/r
            total_potential+=coulomb_u
    total_energy=total_kinetic + total_potential
    return total_kinetic, total_potential, total_energy
#for aesthetic purposes, we draw a glow
def draw_glow(surface, x, y, base_color, radius):
    #we essentially draw a bunch of circles around the outer one
    #idea inspired from: https://stackoverflow.com/questions/76816065/how-would-i-add-a-glow-around-the-circle-below-in-python-turtle
    #and a few other sources
    glow_layers = [
        (radius+6, (base_color[0]//5, base_color[1]//5, base_color[2]//5)),  # faint, bigger
        (radius+3, (base_color[0]//2, base_color[1]//2, base_color[2]//2)),  # medium
        (radius,   base_color),                                             # strongest, smallest
    ]
    for r, color in glow_layers:
        pygame.draw.circle(surface, color, (int(x), int(y)), int(r))
def compute_individual_energies(charges, central_charge):
    #returns a list of energies of each electron
    energies=[]
    cx, cy = central_charge["pos"]
    qc = central_charge["charge"]
    for i, ch in enumerate(charges):
        vx, vy = ch["vel"]
        speed_sq = vx * vx +vy * vy
        kinetic = 0.5 * speed_sq
        #central charge
        x, y = ch["pos"]
        dx_c = x - cx
        dy_c = y - cy
        r_c = math.sqrt(dx_c * dx_c + dy_c * dy_c)
        coulomb_center = K_COULOMB * qc * ch["charge"] / r_c
        spring_center = 0.5 * K_SPRING * r_c * r_c
        #other electrons
        coulomb_others = 0.0
        for j, other in enumerate(charges):
            if j==i:
                continue
            x2, y2 = other["pos"]
            dx_oo = x - x2
            dy_oo = y - y2
            r_oo = math.sqrt(dx_oo*dx_oo+dy_oo*dy_oo) or 1e-9
            coulomb_others += K_COULOMB * ch["charge"] * other["charge"] / r_oo
            total_potential = coulomb_center + spring_center + coulomb_others
        total_energy = kinetic + total_potential
        energies.append(total_energy)
    return energies    
#_____________
#STEP 3; CONSTRUCT MAIN LOOP
clock = pygame.time.Clock()
running = True
while running:
    dt = clock.tick(60)/1000.0
    for event in pygame.event.get():
        #check if quit
        if event.type==pygame.QUIT:
            running = False
        #check if drag electron
        elif event.type==pygame.MOUSEBUTTONDOWN:
            if event.button==1:
                mx,my=event.pos
                for i, ch in enumerate(negative_charges):
                    x, y = ch["pos"]
                    if distance(mx,my,x,y)< RADIUS_NEG+8:
                        dragging_index=i
                        last_mouse_pos=(mx,my)
                        ch["vel"]=[0,0]
                        break
        #charge is released
        elif event.type==pygame.MOUSEBUTTONUP:
            if event.button==1:
                if dragging_index is not None:
                    mx,my=event.pos
                    dx = mx - last_mouse_pos[0]
                    dy= my - last_mouse_pos[1]
                    negative_charges[dragging_index]["vel"] = [dx*0.5, dy*0.5]
                    dragging_index = None
        elif event.type == pygame.MOUSEMOTION:
            if dragging_index is not None:
                mx, my = event.pos
                negative_charges[dragging_index]["pos"] = [mx,my]
                last_mouse_pos = (mx,my)
    #Clear screen
    screen.fill(BLACK)
    #Draw proton
    cx, cy = central_charge["pos"]
    draw_glow(screen, cx, cy, GLOW_YELLOW, RADIUS_POS)
    pygame.draw.circle(screen, (255, 255, 100), (cx, cy), RADIUS_POS // 2)
    #negative charges
    for i, ch in enumerate(negative_charges):
        if i == dragging_index:
            continue
        fx, fy = 0.0,0.0
        #Force from central charge(coulomb + spring)
        dx_c= ch["pos"][0]-cx
        dy_c= ch["pos"][1]-cy
        dist_c= math.sqrt(dx_c*dx_c+dy_c*dy_c) or 1e-9 
        #Coulomb
        coulomb_mag= K_COULOMB*central_charge["charge"]*ch["charge"]/dist_c/dist_c
        fx_coulomb=coulomb_mag * dx_c / dist_c
        fy_coulomb = coulomb_mag * dy_c / dist_c
        #Spring
        spring_mag = K_SPRING * dist_c
        fx_spring = -spring_mag * dx_c / dist_c
        fy_spring = -spring_mag * dy_c / dist_c
        fx += fx_coulomb + fx_spring
        fy += fy_coulomb + fy_spring
        # Force from other electrons
        for j, other in enumerate(negative_charges):
            if j==i:
                continue
            dx_oo=ch["pos"][0]-other["pos"][0]
            dy_oo=ch["pos"][1]-other["pos"][1]
            dist_oo= math.sqrt(dx_oo*dx_oo+dy_oo*dy_oo) or 1e-9
            coulomb_mag_oo = K_COULOMB * ch["charge"]*other["charge"]/dist_oo/dist_oo
            fx_oo=coulomb_mag_oo*dx_oo/dist_oo
            fy_oo=coulomb_mag_oo*dy_oo/dist_oo
            fx+=fx_oo
            fy+=fy_oo
        #Magnetic force
        vx,vy=ch["vel"]
        q=ch["charge"]
        fx_mag=q*(vy*B_FIELD)
        fy_mag=q*(-vx*B_FIELD)
        fx+=fx_mag
        fy+=fy_mag
        #Update velocity
        ch["vel"][0]+=fx*TIME_STEP
        ch["vel"][1]+=fy*TIME_STEP
    for i, ch in enumerate(negative_charges):
        if i == dragging_index:
            continue
        ch["vel"][0]*=FRICTION
        ch["vel"][1]*=FRICTION
        ch["pos"][0]+=ch["vel"][0]*TIME_STEP
        ch["pos"][1]+=ch["vel"][1]*TIME_STEP
    #Handling collisions
    n_charges=len(negative_charges)
    for i in range(n_charges):
        if i==dragging_index:
            continue
        for j in range(i+1, n_charges):
            if j == dragging_index:
                continue
            pi=negative_charges[i]["pos"]
            pj=negative_charges[j]["pos"]
            di_j=distance(pi[0],pi[1],pj[0],pj[1])
            if di_j < (RADIUS_NEG*2):
                #collision
                vi, vj = negative_charges[i]["vel"], negative_charges[j]["vel"]
                new_vi, new_vj = elastic_collision_2d(pi, vi, pj, vj)
                negative_charges[i]["vel"]=new_vi
                negative_charges[j]["vel"]=new_vj
                #new speed done, now we seperate
                overlap = (RADIUS_NEG*2 - di_j)*0.5
                nx = (pi[0]-pj[0])/(di_j or 1e-9)
                ny = (pi[1]-pj[1])/(di_j or 1e-9)
                negative_charges[i]["pos"][0]+=nx*overlap
                negative_charges[i]["pos"][1]+=ny*overlap
                negative_charges[j]["pos"][0]-=nx*overlap
                negative_charges[j]["pos"][1]-=ny*overlap
    # electron-proton collisions
    for i, ch in enumerate(negative_charges):
        if i == dragging_index:
            continue
        px, py = ch["pos"]
        dist_to_center = distance(px,py,cx,cy)
        #sum of rad
        collision_dist = RADIUS_NEG + RADIUS_POS
        if dist_to_center < collision_dist:
            #overlap found
            nx = (px-cx)/(dist_to_center or 1e-9)
            ny = (py-cy)/(dist_to_center or 1e-9)
            #reflect v
            ch["vel"]=reflect_velocity(ch["vel"], (nx,ny))
            #finally, we seperate
            overlap=collision_dist-dist_to_center
            ch["pos"][0]+=nx*overlap
            ch["pos"][1]+=ny*overlap
        #Finally, we draw our negative charges
    for ch in negative_charges:
        #append current pos to trail
        ch["trail"].append(tuple(ch["pos"]))
        if len(ch["trail"]) > MAX_TRAIL_LENGTH:
            ch["trail"].pop(0)
        if len(ch["trail"])>1:
            pygame.draw.lines(screen, (80,80,150), False, ch["trail"], 2)
        #draw the glow effect
        x, y = ch["pos"]
        draw_glow(screen, x, y, GLOW_BLUE, RADIUS_NEG)
        #draw circle
        pygame.draw.circle(screen, (200,200,255), (int(x), int(y)), RADIUS_NEG//2)
        #DRAW SPRING
        pygame.draw.line(screen, (50,50,50), (int(cx), int(cy)), (int(x), int(y)), 1)
    #Lastly, we compute the screen writings
    kin, pot, tot = compute_energy(negative_charges)
    font = pygame.font.SysFont(None, 22)
    energy_text = f"Kinetic: {kin:6.2f} | Potential: {pot:6.2f} | Total: {tot:6.2f}"
    text_surf = font.render(energy_text, True, WHITE)
    screen.blit(text_surf, (10,10))
    #now we display the highest energy
    #because the list is so small, we can simply do a search
    max_energy = 0
    energies = compute_individual_energies(negative_charges, central_charge)
    for i in energies:
        if i>max_energy:
            max_energy=i
    print("Max energy of a single particle: " + str(max_energy))
    #update display
    pygame.display.flip()
pygame.quit()
