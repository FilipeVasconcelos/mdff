#!/usr/bin/env python3
# ===============================================================
# name        : read_test_table
# author      : fmv
# date        : somewhere in march-april 2014 v1.0
#             : rewrote in 2023 (it was kinda cringe)
# description : this python script reads the quench.config global
#               parameters and those related to the quench. Then 
#               it generates "sed" scripts according to the input
#               parameters together with the DOALLC DOALLMD exec-
#               ution sequence.
# ===============================================================


# ------------------------------------------------
# main function to read the quench.config file
# it returns variables , newtable which are list of 
# the main lines of quench.config.
# variables : global parameters 
#             for item in var:
#               item[0] = name
#               item[1] = value
# newtable  : quench table
# ------------------------------------------------
def read_quench(filename):
    storing_table = False
    variables=[]
    table=[]
    with open(filename,'r') as f:
        for line in f.readlines():
            if len(line.split())==0 : continue
            if line.split()[0] == "TABLE:" :
                storing_table = True
            if storing_table and line.split()[0] == "|" and line.split()[1] != "TEST" :
                table.append(line.split())
            if storing_table : continue
            variables.append(line.split())
    print("found ",len ( variables ), " variables defined in test.config :")
    for item in variables:
        print(item[0])

    print("found ",len (table), " test defined in test.config :")
    newtable=[]
    for item in table:
        newline=[]
        newline=list(filter(lambda x: x != "|", item))
        newtable.append(newline)
    return variables,newtable

# ------------------------------------------------
def sed_sub(regex,repl,first=False,last=False,indent=4,newline=True):
    out=''
    if not first : out+=indent*" "
    out+=f"-e \"s/__{regex}__/{repl}/g\" "
    if not last : out+="\\"
    if newline :  out+="\n"
    return out

def val_table(val):
    return ".true." if val == "YES" else ".false."

def sed_table(strings,items):
    return ''.join(sed_sub(s,val_table(i),first=False,last=k==len(strings)-1,newline=k!=len(strings)-1) for k,(s,i) in enumerate(zip(strings,items)))

# ------------------------------------------------
def write_script(variables,table):
    command="sed "
    argument="$1"
    with open('DOALLC',"w") as fdo:
        for row,items in enumerate(table):
            print("test ",items[0],items)
            fdo.write('Docontrol '+' '.join(map(lambda x:str(x),items))+'\n')
            with open("scr"+str(items[0]),'w') as fout:
                # first write the sed script for the global parameters 
                # no matters it exists or not in the template 
                fout.write(command)
                for k,item in enumerate(variables):
                    fout.write(sed_sub(*item,first=k==0,last=False,indent=len(command)))
                fout.write(sed_table(["BMHFT","BMHFTD","COUL"],items[1:4]))
                fout.write(argument)
    return
# ============================================================================
    
if __name__=="__main__":
    import sys
    print(sys.argv[0]+"")
    print("""# ------------------------------------------------------------------
# description : this python script reads the quench.config global
                parameters and those related to the quench. Then
                it generates "sed" scripts according to the input
                parameters together with the DOALLC 
                or DOALLMD execution sequence.
# ------------------------------------------------------------------""")
    filename=sys.argv[1]
    print("reading filename table file")
    write_script(*read_quench(filename))



