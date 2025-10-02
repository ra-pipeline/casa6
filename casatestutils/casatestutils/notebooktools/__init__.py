"""scripts package for small utilities"""
# package init
def openTable(tableName):
    try:
        import casatools
        tb = casatools.table()
        tb.open(str(tableName))
        tb.close()
        return True
    except:
        return False